//! Parallel multi-chunk parsing.
//!
//! Provides work-stealing execution across multiple threads
//! for slices, files, and streams, with parallel decompression for BGZF, zstd, and plain gzip (`rapidgzip` feature).

use crate::config::*;
use crate::input::*;
use crate::parser::*;
use core::cell::RefCell;
use core::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::fs::File;
#[cfg(feature = "rapidgzip")]
use std::io::{self, Write};
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
#[cfg(feature = "paraseq")]
use std::sync::Condvar;
use std::sync::mpsc::{Receiver, SyncSender, channel, sync_channel};
use std::sync::{Mutex, OnceLock};

/// Target bytes per chunk when a compressed stream is decompressed by a single thread
const STREAM_CHUNK_LEN: usize = 4 << 20;

/// A record longer than a stream chunk is sent to its worker in pieces of a chunk divided by this
const PIECES_PER_CHUNK: usize = 16;

/// Alignment of the offsets, lengths and buffers of reads bypassing the page cache (`O_DIRECT`)
#[cfg(unix)]
const DIRECT_ALIGN: usize = 4096;
/// Stripe alignment for sequential direct reads, so reads after the first stay 4 KiB- and stripe-aligned
#[cfg(unix)]
const DIRECT_STRIPE_ALIGN: usize = 1 << 20;
/// Bytes per read of a file bypassing the page cache, large since the kernel then reads nothing ahead
const DIRECT_READ_LEN: usize = 4 << 20;

/// Maximum bytes per chunk in [`ParallelFastxParser::process_parallel`], where a chunk is a batch
#[cfg(feature = "paraseq")]
const PARASEQ_MAX_CHUNK_LEN: usize = 16 << 20;

/// Callbacks of the worker threads: `init` creates the state of a worker from its index,
/// `process` parses a chunk given its index in stream order, `finish` turns the state into the
/// result of the worker. Running a job returns the results of the workers, in worker order.
struct Job<const CONFIG: Config, Init, Process, Finish> {
    init: Init,
    process: Process,
    finish: Finish,
}

/// Where the compressed frames of a file are read from, and if the page cache is bypassed.
#[derive(Clone, Copy)]
enum FramesSource<'a> {
    Slice(&'a [u8]),
    File(&'a Path, bool),
}

/// Coordinates worker threads so `on_batch_complete` runs in stream order.
#[cfg(feature = "paraseq")]
struct OrderGate {
    state: Mutex<usize>,
    cond: Condvar,
}

/// Worker state of [`ParallelFastxParser::process_parallel`].
/// Poisons the gate when dropped before `finish`, so an error or a panic cannot block other workers.
#[cfg(feature = "paraseq")]
struct ParaseqWorker<'a, P> {
    processor: P,
    gate: Option<&'a OrderGate>,
}

#[cfg(feature = "paraseq")]
impl OrderGate {
    const POISONED: usize = usize::MAX;

    const fn new() -> Self {
        Self {
            state: Mutex::new(0),
            cond: Condvar::new(),
        }
    }

    fn wait_turn(&self, ticket: usize) {
        let mut cur = self.state.lock().unwrap();
        while *cur != ticket && *cur != Self::POISONED {
            cur = self.cond.wait(cur).unwrap();
        }
        drop(cur);
    }

    fn advance(&self, ticket: usize) {
        let mut cur = self.state.lock().unwrap();
        if *cur != Self::POISONED && ticket + 1 > *cur {
            *cur = ticket + 1;
            drop(cur);
            self.cond.notify_all();
        }
    }

    fn poison(&self) {
        let mut cur = self.state.lock().unwrap();
        *cur = Self::POISONED;
        drop(cur);
        self.cond.notify_all();
    }
}

#[cfg(feature = "paraseq")]
impl<P> Drop for ParaseqWorker<'_, P> {
    fn drop(&mut self) {
        if let Some(gate) = self.gate {
            gate.poison();
        }
    }
}

#[cfg(any(feature = "gz", feature = "zstd"))]
mod frames;
#[cfg(feature = "zstd")]
pub(crate) use frames::zstd_frame_sizes;
#[cfg(test)]
mod tests;

impl<const CONFIG: Config, T, State, Init, Process, Finish> Job<CONFIG, Init, Process, Finish>
where
    State: Send,
    Init: Fn(usize) -> T + Sync,
    Process: Fn(&mut T, usize, FastxParser<'_, CONFIG>) -> Result<()> + Sync,
    Finish: Fn(T) -> Result<State> + Sync,
{
    fn run(&self, parser: ParallelFastxParser<'_, CONFIG>) -> Result<Vec<State>> {
        let (threads, chunks, max_chunk_len, bypass) = (
            parser.threads,
            parser.chunks,
            parser.max_chunk_len,
            parser.bypass_page_cache,
        );
        THREAD_FILE.with_borrow_mut(|cached| *cached = None);
        match parser.source {
            ParallelSource::Slice(slice) => self.run_bytes(slice, threads, chunks, max_chunk_len),
            ParallelSource::Mmap(path) => {
                let mmap = unsafe { memmap2::Mmap::map(&File::open(&path)?)? };
                self.run_bytes(&mmap, threads, chunks, max_chunk_len)
            }
            ParallelSource::File(path) => {
                self.run_file(&path, bypass, threads, chunks, max_chunk_len)
            }
            ParallelSource::Reader(reader) => {
                self.run_stream(decompress(reader, threads)?, threads, max_chunk_len)
            }
        }
    }

    fn run_single(&self, parser: Result<FastxParser<'_, CONFIG>>) -> Result<Vec<State>> {
        let mut state = (self.init)(0);
        (self.process)(&mut state, 0, parser?)?;
        Ok(vec![(self.finish)(state)?])
    }

    fn run_workers_with<W>(
        &self,
        threads: usize,
        init_scratch: impl Fn() -> W + Sync,
        work: impl Fn(&mut T, &mut W, usize) -> Option<Result<()>> + Sync,
    ) -> Result<Vec<State>> {
        let next_ticket = &AtomicUsize::new(threads);
        let stop = &AtomicBool::new(false);
        let init_scratch = &init_scratch;
        let work = &work;
        std::thread::scope(|scope| {
            // Collected to spawn all the threads before joining them.
            #[allow(clippy::needless_collect)]
            let handles: Vec<_> = (0..threads)
                .map(|worker| {
                    scope.spawn(move || -> Result<State> {
                        crate::parser::enable_dna_reuse();
                        let mut state = (self.init)(worker);
                        let mut scratch = init_scratch();
                        let mut ticket = worker;
                        while !stop.load(Ordering::Relaxed)
                            && let Some(res) = work(&mut state, &mut scratch, ticket)
                        {
                            res.inspect_err(|_| stop.store(true, Ordering::Relaxed))?;
                            ticket = next_ticket.fetch_add(1, Ordering::Relaxed);
                        }
                        (self.finish)(state).inspect_err(|_| stop.store(true, Ordering::Relaxed))
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        })
    }

    /// Parses `num_chunks` chunks delimited by `split`, an empty chunk gives an empty parser.
    /// `split(i)` is the first record start between cuts `i` and `i + 1`, if any, so that each
    /// byte is scanned once when records are longer than chunks. Each worker thread owns a
    /// scratch value created by `init_scratch` and reused across chunks.
    fn run_chunks<P, W>(
        &self,
        num_chunks: usize,
        threads: usize,
        (first, last): (P, P),
        init_scratch: impl Fn() -> W + Sync,
        split: impl Fn(&mut W, usize) -> Option<P> + Sync,
        parse_chunk: impl Fn(&mut T, &mut W, usize, P, P) -> Result<()> + Sync,
    ) -> Result<Vec<State>>
    where
        P: Copy + Send + Sync,
    {
        let splits: Vec<OnceLock<P>> = (0..=num_chunks).map(|_| OnceLock::new()).collect();
        let window_starts: Vec<OnceLock<Option<P>>> =
            (0..num_chunks).map(|_| OnceLock::new()).collect();
        let _ = splits[0].set(first);
        let _ = splits[num_chunks].set(last);
        // Each window is scanned once, threads only wait on later cuts and windows (no cycle)
        let resolve = |scratch: &mut W, i: usize| {
            *splits[i].get_or_init(|| {
                let mut j = i;
                let start = loop {
                    if let Some(&start) = splits[j].get() {
                        break start;
                    }
                    if let Some(start) = *window_starts[j].get_or_init(|| split(scratch, j)) {
                        break start;
                    }
                    j += 1;
                };
                for skipped in &splits[i + 1..=j] {
                    let _ = skipped.set(start);
                }
                start
            })
        };
        self.run_workers_with(
            threads.min(num_chunks),
            init_scratch,
            |state, scratch, i| {
                if i >= num_chunks {
                    return None;
                }
                let end = resolve(scratch, i + 1);
                let start = resolve(scratch, i);
                Some(parse_chunk(state, scratch, i, start, end))
            },
        )
    }

    fn run_produced(
        &self,
        threads: usize,
        max_chunk_len: usize,
        produce: impl FnOnce(Splitter) -> Result<()> + Send,
    ) -> Result<Vec<State>> {
        let chunk_len = STREAM_CHUNK_LEN.min(max_chunk_len);
        let (chunk_sender, chunks) = sync_channel(threads);
        let (free_sender, free) = channel();
        let chunks = Mutex::new(chunks);
        // Dropped when the workers are done, which stops the producer thread
        let work = move |state: &mut T, reader_buf: &mut Vec<u8>, _| {
            let (ticket, mut chunk, pieces): StreamChunk = chunks.lock().unwrap().recv().ok()?;
            let res = if pieces.is_some() {
                let mut reader = PieceReader {
                    piece: core::mem::take(&mut chunk),
                    pos: 0,
                    pieces,
                    free: &free_sender,
                };
                let res = FastxParser::from_raw_reader_with_buf(&mut reader, reader_buf)
                    .and_then(|p| (self.process)(state, ticket, p));
                chunk = reader.piece;
                res
            } else {
                FastxParser::from_slice(&chunk).and_then(|p| (self.process)(state, ticket, p))
            };
            let was_small = chunk.len() <= 2 * chunk_len;
            chunk.clear();
            if was_small {
                chunk.shrink_to(2 * chunk_len);
            }
            let _ = free_sender.send(chunk);
            Some(res)
        };
        std::thread::scope(|scope| {
            let sent =
                scope.spawn(move || produce(Splitter::new(chunk_len, threads, free, chunk_sender)));
            let res = self.run_workers_with(threads, Vec::new, work);
            sent.join().unwrap()?;
            res
        })
    }

    fn run_stream(
        &self,
        reader: impl Read + Send,
        threads: usize,
        max_chunk_len: usize,
    ) -> Result<Vec<State>> {
        self.run_produced(threads, max_chunk_len, move |splitter| {
            send_chunks(reader, splitter)
        })
    }

    #[cfg(feature = "rapidgzip")]
    fn run_gzip(
        &self,
        source: &(impl rapidgzip_core::ReadAt + ?Sized),
        threads: usize,
        max_chunk_len: usize,
    ) -> Result<Vec<State>> {
        self.run_produced(threads, max_chunk_len, move |splitter| {
            send_gzip(source, threads, splitter)
        })
    }

    fn run_slice(
        &self,
        data: &[u8],
        threads: usize,
        custom_chunks: Option<usize>,
        max_chunk_len: usize,
    ) -> Result<Vec<State>> {
        if (threads == 1 && data.len() <= max_chunk_len) || data.len() < 32 * 1024 {
            return self.run_single(FastxParser::from_slice(data));
        }
        let format = Format::try_from_byte(data[0])?;
        let num_chunks = custom_chunks
            .unwrap_or(threads * 4)
            .max(data.len().div_ceil(max_chunk_len))
            .min(data.len() / (16 * 1024));
        let chunk_len = data.len() / num_chunks;
        self.run_chunks(
            num_chunks,
            threads,
            (0, data.len()),
            || (),
            |(), i| {
                let window_end = if i + 1 < num_chunks {
                    (i + 1) * chunk_len
                } else {
                    data.len()
                };
                format.find_record_start(&data[..window_end], i * chunk_len)
            },
            |state, (), ticket, start, end| {
                (self.process)(state, ticket, FastxParser::from_slice(&data[start..end])?)
            },
        )
    }

    fn run_bytes(
        &self,
        mmap: &[u8],
        threads: usize,
        custom_chunks: Option<usize>,
        max_chunk_len: usize,
    ) -> Result<Vec<State>> {
        let Some(format) = CompressionFormat::from_bytes(mmap) else {
            return self.run_slice(mmap, threads, custom_chunks, max_chunk_len);
        };
        self.run_compressed(
            FramesSource::Slice(mmap),
            format,
            threads,
            custom_chunks,
            max_chunk_len,
        )
    }

    // Parallel decompression of independent frames, or a single decompression thread otherwise.
    #[cfg_attr(not(any(feature = "gz", feature = "zstd")), allow(unused_variables))]
    fn run_compressed(
        &self,
        source: FramesSource<'_>,
        format: CompressionFormat,
        threads: usize,
        custom_chunks: Option<usize>,
        max_chunk_len: usize,
    ) -> Result<Vec<State>> {
        if threads > 1 {
            match format {
                #[cfg(feature = "gz")]
                CompressionFormat::Gzip | CompressionFormat::Bgzf => {
                    // If the input does not end with a BGZF block, decode it as general gzip
                    if format == CompressionFormat::Bgzf
                        && let Some(len) = frames::bgzf_input_len(source)?
                    {
                        return self.run_frames::<frames::BgzfDecoder, _>(
                            len,
                            || frames::BgzfBlocks::new(source),
                            threads,
                            custom_chunks,
                            max_chunk_len,
                        );
                    }
                    #[cfg(feature = "rapidgzip")]
                    match source {
                        FramesSource::Slice(slice) => {
                            return self.run_gzip(slice, threads, max_chunk_len);
                        }
                        FramesSource::File(path, bypass) => {
                            let (file, direct) = open_file(path, bypass)?;
                            if file.metadata()?.file_type().is_file() {
                                let file = FileReader::new(file, 0, direct);
                                return self.run_gzip(&file, threads, max_chunk_len);
                            }
                        }
                    }
                }
                #[cfg(feature = "zstd")]
                CompressionFormat::Zstd | CompressionFormat::Pzstd => {
                    let zstd_frames = match source {
                        FramesSource::Slice(slice) => {
                            frames::index_zstd_frames(&mut std::io::Cursor::new(slice))
                        }
                        FramesSource::File(path, _) => {
                            frames::index_zstd_frames(&mut File::open(path)?)
                        }
                    };
                    // `None` if the input does not end with a frame, the single decoder reports it
                    if let Some(zstd_frames) = zstd_frames.filter(|frames| frames.len() > 1) {
                        let len = zstd_frames.last().map_or(0, |f| f.comp_offset + f.comp_len);
                        return self.run_frames::<frames::ZstdDecoder, _>(
                            len,
                            || frames::ZstdFrames::new(source, &zstd_frames),
                            threads,
                            custom_chunks,
                            max_chunk_len,
                        );
                    }
                }
                _ => {}
            }
        }
        // The read-ahead of `from_file` is about 3% faster than `run_stream` on one thread
        if threads == 1 {
            return self.run_single(match source {
                FramesSource::Slice(slice) => FastxParser::from_reader(std::io::Cursor::new(slice)),
                FramesSource::File(path, bypass) => open_single(path, bypass),
            });
        }
        let reader: Box<dyn Read + Send + '_> = match source {
            FramesSource::Slice(slice) => Box::new(std::io::Cursor::new(slice)),
            FramesSource::File(path, bypass) => open_stream(path, bypass)?,
        };
        self.run_stream(decompress(reader, threads)?, threads, max_chunk_len)
    }

    fn run_file(
        &self,
        path: &Path,
        bypass: bool,
        threads: usize,
        custom_chunks: Option<usize>,
        max_chunk_len: usize,
    ) -> Result<Vec<State>> {
        if let Some(format) = CompressionFormat::from_path(path)? {
            return self.run_compressed(
                FramesSource::File(path, bypass),
                format,
                threads,
                custom_chunks,
                max_chunk_len,
            );
        }

        let mut file = File::open(path)?;
        let file_len = file.metadata()?.len();
        if (threads == 1 && file_len <= max_chunk_len as u64) || file_len < 32 * 1024 {
            return self.run_single(open_single(path, bypass));
        }
        let mut first_byte = [0u8; 1];
        file.read_exact(&mut first_byte)?;
        let format = Format::try_from_byte(first_byte[0])?;
        let num_chunks = custom_chunks
            .unwrap_or(threads * 4)
            .max(file_len.div_ceil(max_chunk_len as u64) as usize)
            .min((file_len / (16 * 1024)) as usize);
        let chunk_len = file_len / num_chunks as u64;
        self.run_chunks(
            num_chunks,
            threads,
            (0, file_len),
            || (Vec::new(), Vec::new(), Vec::new()),
            |(probe_buf, _, _), i| {
                let pos = i as u64 * chunk_len;
                let window_end = if i + 1 < num_chunks {
                    pos + chunk_len
                } else {
                    file_len
                };
                with_thread_file(path, bypass, |f, direct| {
                    let reader = FileReader::new(f, pos, direct);
                    probe_file_record_start(reader, pos, window_end, file_len, format, probe_buf)
                })
                .unwrap_or(Some(pos))
            },
            |state, (_, reader_buf, direct_buf), ticket, start, end| {
                with_thread_file(path, bypass, |file, direct| {
                    #[cfg(unix)]
                    if direct {
                        let file = DirectBufReader::new(file, start, end, direct_buf);
                        let parser = FastxParser::from_raw_reader_with_buf(file, reader_buf)?;
                        return (self.process)(state, ticket, parser);
                    }
                    #[cfg(not(unix))]
                    let _ = (direct, direct_buf);
                    file.seek(SeekFrom::Start(start))?;
                    let parser =
                        FastxParser::from_raw_reader_with_buf(file.take(end - start), reader_buf)?;
                    (self.process)(state, ticket, parser)
                })
            },
        )
    }
}

/// Sends the content of `reader` in chunks cut before a record start, see [`Splitter`].
fn send_chunks(mut reader: impl Read, mut splitter: Splitter) -> Result<()> {
    loop {
        let missing = splitter.target.saturating_sub(splitter.buf.len());
        if (&mut reader)
            .take(missing as u64)
            .read_to_end(&mut splitter.buf)?
            < missing
        {
            splitter.finish();
            return Ok(());
        }
        if !splitter.split()? {
            return Ok(());
        }
    }
}

/// A chunk in stream order, with the pieces of its last record if that record is streamed.
type StreamChunk = (usize, Vec<u8>, Option<Receiver<Vec<u8>>>);

/// Cuts a stream into chunks of `chunk_len` bytes or more, before a record start. A FASTA record
/// longer than that is sent to the worker of its chunk in pieces of `chunk_len / 16` bytes,
/// instead of being copied into one growing chunk.
struct Splitter {
    chunk_len: usize,
    format: Option<Format>,
    // A cut is searched from `search_from` once `buf` holds `target` bytes
    target: usize,
    search_from: usize,
    buf: Vec<u8>,
    ticket: usize,
    // Sender of the pieces of the streamed record, `Some(None)` if its worker stopped reading
    stream: Option<Option<SyncSender<Vec<u8>>>>,
    // A streamed record can run ahead of its worker by as much as the chunk queue holds
    pieces_ahead: usize,
    free: Receiver<Vec<u8>>,
    chunks: SyncSender<StreamChunk>,
    #[cfg(feature = "rapidgzip")]
    stop: Option<Result<()>>,
}

impl Splitter {
    const fn new(
        chunk_len: usize,
        threads: usize,
        free: Receiver<Vec<u8>>,
        chunks: SyncSender<StreamChunk>,
    ) -> Self {
        Self {
            chunk_len,
            format: None,
            target: chunk_len + chunk_len.div_ceil(PIECES_PER_CHUNK),
            search_from: chunk_len,
            buf: Vec::new(),
            ticket: 0,
            stream: None,
            pieces_ahead: PIECES_PER_CHUNK * threads,
            free,
            chunks,
            #[cfg(feature = "rapidgzip")]
            stop: None,
        }
    }

    /// Sends what `buf` holds up to the next record start, or a piece of a long FASTA record.
    /// Returns `false` once the workers are gone.
    fn split(&mut self) -> Result<bool> {
        let format = match self.format {
            Some(format) => format,
            None => *self.format.insert(Format::try_from_byte(self.buf[0])?),
        };
        let piece_len = self.chunk_len.div_ceil(PIECES_PER_CHUNK);
        if let Some(cut) = format.find_record_start(&self.buf, self.search_from) {
            let mut next = self.free.try_recv().unwrap_or_default();
            next.extend_from_slice(&self.buf[cut..]);
            self.buf.truncate(cut);
            let sent = self.send(next, false);
            (self.target, self.search_from) = (self.chunk_len + piece_len, self.chunk_len);
            Ok(sent)
        } else if format == Format::Fasta {
            // The last byte is kept to check if the next piece starts a record
            let mut next = self.free.try_recv().unwrap_or_default();
            next.push(self.buf.pop().unwrap());
            (self.target, self.search_from) = (1 + piece_len, 1);
            Ok(self.send(next, true))
        } else {
            self.target = self.chunk_len + (self.buf.len() - self.chunk_len) * 2;
            Ok(true)
        }
    }

    /// Replaces `buf` with `next` and sends it, as a chunk or as a piece of the streamed record.
    fn send(&mut self, next: Vec<u8>, keep_streaming: bool) -> bool {
        let data = core::mem::replace(&mut self.buf, next);
        if let Some(stream) = &mut self.stream {
            if stream.as_ref().is_some_and(|s| s.send(data).is_err()) {
                *stream = None;
            }
            if !keep_streaming {
                self.stream = None;
            }
            return true;
        }
        let pieces = keep_streaming.then(|| {
            let (sender, pieces) = sync_channel(self.pieces_ahead);
            self.stream = Some(Some(sender));
            pieces
        });
        self.ticket += 1;
        self.chunks.send((self.ticket - 1, data, pieces)).is_ok()
    }

    fn finish(&mut self) {
        if !self.buf.is_empty() || self.stream.is_some() {
            self.send(Vec::new(), false);
        }
    }
}

#[cfg(feature = "rapidgzip")]
impl Write for Splitter {
    fn write(&mut self, mut data: &[u8]) -> io::Result<usize> {
        let written = data.len();
        while !data.is_empty() {
            let take = self.target.saturating_sub(self.buf.len()).min(data.len());
            self.buf.extend_from_slice(&data[..take]);
            data = &data[take..];
            if self.buf.len() >= self.target {
                match self.split() {
                    Ok(true) => {}
                    stop => {
                        self.stop = Some(stop.map(|_| ()));
                        return Err(io::Error::other(""));
                    }
                }
            }
        }
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Reads a chunk, then the pieces of its streamed record until the splitter closes the stream.
struct PieceReader<'a> {
    piece: Vec<u8>,
    pos: usize,
    pieces: Option<Receiver<Vec<u8>>>,
    free: &'a std::sync::mpsc::Sender<Vec<u8>>,
}

impl Read for PieceReader<'_> {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        while self.pos == self.piece.len() {
            let Some(next) = self.pieces.as_ref().and_then(|p| p.recv().ok()) else {
                return Ok(0);
            };
            let mut used = core::mem::replace(&mut self.piece, next);
            used.clear();
            let _ = self.free.send(used);
            self.pos = 0;
        }
        let n = (self.piece.len() - self.pos).min(out.len());
        out[..n].copy_from_slice(&self.piece[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

#[cfg(feature = "rapidgzip")]
fn send_gzip(
    source: &(impl rapidgzip_core::ReadAt + ?Sized),
    threads: usize,
    mut writer: Splitter,
) -> Result<()> {
    let decoder = rapidgzip_core::Decoder::builder()
        .decoder_threads(threads)
        .build()
        .map_err(|e| Error::decompression(e.to_string()))?;
    match decoder.decode(source, &mut writer) {
        Ok(_) => {
            writer.finish();
            Ok(())
        }
        Err(err) => {
            if let Some(stop) = writer.stop {
                return stop;
            }
            match err {
                rapidgzip_core::DecodeError::Io { source, .. } => {
                    Err(io::Error::new(source.kind(), source).into())
                }
                other => Err(Error::decompression(other.to_string())),
            }
        }
    }
}

/// Probes a file for the first record start in `approx_pos..window_end`, if any.
fn probe_file_record_start(
    mut file: FileReader<&mut File>,
    approx_pos: u64,
    window_end: u64,
    file_len: u64,
    format: Format,
    buf: &mut Vec<u8>,
) -> Result<Option<u64>> {
    if approx_pos == 0 || approx_pos >= file_len {
        return Ok(Some(approx_pos.min(file_len)));
    }
    if buf.len() < 64 * 1024 {
        buf.resize(64 * 1024, 0);
    }
    let mut probe_pos = approx_pos.saturating_sub(1);
    while probe_pos + 1 < window_end {
        file.seek_to(probe_pos)?;
        let to_read = ((file_len - probe_pos) as usize).min(buf.len());
        if to_read == 0 {
            break;
        }
        file.read_exact(&mut buf[..to_read])?;
        let approx_in_slice = approx_pos.saturating_sub(probe_pos) as usize;
        if let Some(cand) = format.find_record_start(&buf[..to_read], approx_in_slice) {
            let start = probe_pos + cand as u64;
            return Ok((start < window_end).then_some(start));
        }
        if probe_pos + to_read as u64 >= file_len {
            break;
        }
        probe_pos += to_read as u64 - 1;
    }
    Ok(None)
}

thread_local! {
    static THREAD_FILE: RefCell<Option<(PathBuf, bool, bool, File)>> = const { RefCell::new(None) };
    #[cfg(unix)]
    static DIRECT_BUF: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Runs `f` on `path` opened once per thread (reopening it per chunk costs 5-10% at 8 threads).
/// The calling thread also uses it, so the cached file is replaced when `path` changes, and
/// dropped at the start of each run in case the file was replaced.
fn with_thread_file<T>(
    path: &Path,
    bypass: bool,
    f: impl FnOnce(&mut File, bool) -> Result<T>,
) -> Result<T> {
    THREAD_FILE.with_borrow_mut(|cached| match cached {
        Some((cached_path, cached_bypass, direct, file))
            if cached_path == path && *cached_bypass == bypass =>
        {
            f(file, *direct)
        }
        _ => {
            let (file, direct) = open_file(path, bypass)?;
            let (_, _, direct, file) = cached.insert((path.to_path_buf(), bypass, direct, file));
            f(file, *direct)
        }
    })
}

/// Opens `path`, with `O_DIRECT` to bypass the page cache if `bypass` on Linux, unless the file
/// system does not support it. Returns the file and whether direct I/O is active.
fn open_file(path: &Path, bypass: bool) -> std::io::Result<(File, bool)> {
    let file = File::open(path)?;
    #[cfg(target_os = "linux")]
    let direct = if bypass {
        let fd = std::os::fd::AsRawFd::as_raw_fd(&file);
        // SAFETY: only sets a flag of an open file descriptor, a failure keeps the page cache
        let flags = unsafe { libc::fcntl(fd, libc::F_GETFL) };
        flags >= 0 && unsafe { libc::fcntl(fd, libc::F_SETFL, flags | libc::O_DIRECT) } == 0
    } else {
        false
    };
    #[cfg(not(target_os = "linux"))]
    let direct = {
        let _ = bypass;
        false
    };
    Ok((file, direct))
}

/// Opens `path` to read it in order, in reads of [`DIRECT_READ_LEN`] if it bypasses the page cache
/// since the kernel then reads nothing ahead.
fn open_stream(path: &Path, bypass: bool) -> std::io::Result<Box<dyn Read + Send>> {
    let (file, direct) = open_file(path, bypass)?;
    #[cfg(unix)]
    if direct {
        return Ok(Box::new(DirectBufReader::new(
            file,
            0,
            u64::MAX,
            Vec::new(),
        )));
    }
    #[cfg(not(unix))]
    let _ = direct;
    Ok(Box::new(file))
}

/// Opens `path` for a single parser, through [`DirectBufReader`] if it bypasses the page cache.
fn open_single<'a, const CONFIG: Config>(
    path: &Path,
    bypass: bool,
) -> Result<FastxParser<'a, CONFIG>> {
    if bypass {
        let (file, direct) = open_file(path, true)?;
        #[cfg(unix)]
        if direct {
            return FastxParser::from_reader(DirectBufReader::new(file, 0, u64::MAX, Vec::new()));
        }
        #[cfg(not(unix))]
        let _ = direct;
    }
    FastxParser::from_file(path)
}

/// Reads a file from `pos` (where it was sought to), see [`read_direct_at`] if `bypass`.
struct FileReader<F> {
    file: F,
    pos: u64,
    #[cfg_attr(not(unix), allow(dead_code))]
    bypass: bool,
}

impl<F> FileReader<F> {
    const fn new(file: F, pos: u64, bypass: bool) -> Self {
        Self { file, pos, bypass }
    }
}

impl FileReader<&mut File> {
    fn seek_to(&mut self, pos: u64) -> std::io::Result<()> {
        self.pos = self.file.seek(SeekFrom::Start(pos))?;
        Ok(())
    }
}

impl<F: core::borrow::Borrow<File>> Read for FileReader<F> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        #[cfg(unix)]
        if self.bypass {
            let len = read_direct_at(self.file.borrow(), self.pos, buf)?;
            self.pos += len as u64;
            return Ok(len);
        }
        self.file.borrow().read(buf)
    }
}

#[cfg(feature = "rapidgzip")]
impl rapidgzip_core::ReadAt for FileReader<File> {
    fn len(&self) -> io::Result<u64> {
        rapidgzip_core::ReadAt::len(&self.file)
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        #[cfg(unix)]
        if self.bypass {
            return read_direct_at(&self.file, offset, buf);
        }
        rapidgzip_core::ReadAt::read_at(&self.file, offset, buf)
    }
}

/// Buffered direct reader that reads aligned [`DIRECT_READ_LEN`] chunks directly into `buf`
/// (reusable across chunks), avoiding the extra copy and allocation of `BufReader`.
#[cfg(unix)]
struct DirectBufReader<F, B = Vec<u8>> {
    file: F,
    pos: u64,
    end: u64,
    buf: B,
    buf_pos: usize,
    buf_end: usize,
}

#[cfg(unix)]
impl<F, B> DirectBufReader<F, B> {
    const fn new(file: F, pos: u64, end: u64, buf: B) -> Self {
        Self {
            file,
            pos,
            end,
            buf,
            buf_pos: 0,
            buf_end: 0,
        }
    }
}

#[cfg(unix)]
impl<F: core::borrow::Borrow<File>, B: core::borrow::BorrowMut<Vec<u8>>> Read
    for DirectBufReader<F, B>
{
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.buf_pos == self.buf_end {
            let rem = self.end.saturating_sub(self.pos);
            if rem == 0 {
                return Ok(0);
            }
            let aligned_len = DIRECT_READ_LEN as u64 - (self.pos % DIRECT_STRIPE_ALIGN as u64);
            let want = aligned_len.min(rem) as usize;
            let (start, len) =
                read_direct_into(self.file.borrow(), self.pos, want, self.buf.borrow_mut())?;
            if len == 0 {
                return Ok(0);
            }
            self.pos += len as u64;
            self.buf_pos = start;
            self.buf_end = start + len;
        }
        let n = (self.buf_end - self.buf_pos).min(out.len());
        out[..n].copy_from_slice(&self.buf.borrow()[self.buf_pos..self.buf_pos + n]);
        self.buf_pos += n;
        Ok(n)
    }
}

/// Reads up to `max_bytes` (capped to [`DIRECT_READ_LEN`]) of `file` from `pos` into an aligned
/// region of `direct_buf`, returning `(start, len)` of the requested bytes inside `direct_buf`.
#[cfg(unix)]
fn read_direct_into(
    file: &File,
    pos: u64,
    max_bytes: usize,
    direct_buf: &mut Vec<u8>,
) -> std::io::Result<(usize, usize)> {
    let want = max_bytes.min(DIRECT_READ_LEN);
    if want == 0 {
        return Ok((0, 0));
    }
    let skip = pos as usize % DIRECT_ALIGN;
    let len = (skip + want).next_multiple_of(DIRECT_ALIGN);
    if direct_buf.len() < len + DIRECT_ALIGN {
        direct_buf.resize(len + DIRECT_ALIGN, 0);
    }
    let offset = direct_buf.as_ptr().align_offset(DIRECT_ALIGN);
    let aligned = &mut direct_buf[offset..offset + len];
    let read = loop {
        match std::os::unix::fs::FileExt::read_at(file, aligned, pos - skip as u64) {
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            res => break res?,
        }
    };
    Ok((offset + skip, read.saturating_sub(skip).min(want)))
}

/// Reads `file` from `pos` into `buf` with an aligned read into a buffer of the thread, as `O_DIRECT`
/// requires, then copies the bytes asked for (at most [`DIRECT_READ_LEN`]).
#[cfg(unix)]
fn read_direct_at(file: &File, pos: u64, buf: &mut [u8]) -> std::io::Result<usize> {
    DIRECT_BUF.with_borrow_mut(|direct_buf| {
        let (start, len) = read_direct_into(file, pos, buf.len(), direct_buf)?;
        buf[..len].copy_from_slice(&direct_buf[start..start + len]);
        Ok(len)
    })
}

/// Trait for return types of [`ParallelFastxParser::for_each`] and [`ParallelFastxParser::for_each_with`] closures.
///
/// Implemented for `()` (infallible) and [`Result<()>`].
pub trait ParallelResult: crate::sealed::Sealed {
    /// Converts the value returned by the closure into a [`Result`].
    fn into_result(self) -> Result<()>;
}

impl crate::sealed::Sealed for () {}
impl crate::sealed::Sealed for Result<()> {}

impl ParallelResult for () {
    #[inline(always)]
    fn into_result(self) -> Result<()> {
        Ok(())
    }
}

impl ParallelResult for Result<()> {
    #[inline(always)]
    fn into_result(self) -> Result<()> {
        self
    }
}

enum ParallelSource<'a> {
    Slice(&'a [u8]),
    File(PathBuf),
    Mmap(PathBuf),
    Reader(Box<dyn Read + Send + 'a>),
}

/// A parallel multi-threaded parser for FASTA and FASTQ data.
/// Configured via [`ParserOptions`].
///
/// Partitions files or in-memory buffers into record-aligned chunks and distributes them
/// to worker threads. The caller drives the parser loop inside [`for_each`](ParallelFastxParser::for_each)
/// or [`for_each_with`](ParallelFastxParser::for_each_with).
///
/// # Example
///
/// ```rust,no_run
/// use helicase::config::*;
/// use helicase::*;
///
/// // set the options of the parser (at compile-time)
/// const CONFIG: Config = ParserOptions::default().config();
///
/// fn main() -> std::io::Result<()> {
///     let path = "...";
///
///     // process records in parallel with for_each
///     ParallelFastxParser::<CONFIG>::from_file(path)?
///         .threads(8)
///         .for_each(|mut parser| {
///             while let Some(event) = parser.next() {
///                 event?;
///                 let header = parser.get_header();
///                 let seq = parser.get_dna_string();
///                 // ...
///             }
///             Ok(())
///         })?;
///     # Ok(())
/// }
/// ```
pub struct ParallelFastxParser<'a, const CONFIG: Config> {
    source: ParallelSource<'a>,
    threads: usize,
    chunks: Option<usize>,
    max_chunk_len: usize,
    bypass_page_cache: bool,
}

impl<'a, const CONFIG: Config> ParallelFastxParser<'a, CONFIG> {
    fn with_source(source: ParallelSource<'a>) -> Self {
        Self {
            source,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
            chunks: None,
            max_chunk_len: usize::MAX,
            bypass_page_cache: false,
        }
    }

    /// Creates a parallel parser over an in-memory byte slice, with transparent decompression.
    #[inline]
    pub fn from_slice(slice: &'a [u8]) -> Self {
        Self::with_source(ParallelSource::Slice(slice))
    }

    /// Creates a parallel parser for a file on disk using the streaming multi-reader engine.
    ///
    /// Reads records and compressed frames in parallel with bounded memory,
    /// avoiding memory mapping (`mmap`).
    ///
    /// Also see [`from_file_mmap`](Self::from_file_mmap) for zero-copy memory mapping on local SSD/NVMe.
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self> {
        File::open(&path)?;
        Ok(Self::with_source(ParallelSource::File(
            path.as_ref().to_path_buf(),
        )))
    }

    /// Creates a parallel parser for a file on disk using zero-copy memory mapping (`mmap`).
    ///
    /// Supports uncompressed files, gzip, BGZF, and Zstandard.
    /// Yields maximum throughput on local SSD/NVMe storage.
    ///
    /// Also see [`from_file`](Self::from_file) for streaming multi-reader mode with bounded memory.
    pub fn from_file_mmap(path: impl AsRef<Path>) -> Result<Self> {
        File::open(&path)?;
        Ok(Self::with_source(ParallelSource::Mmap(
            path.as_ref().to_path_buf(),
        )))
    }

    /// Creates a parallel parser for an arbitrary streaming reader.
    ///
    /// The reader is decompressed by a single thread, which distributes chunks to the workers.
    #[inline]
    pub fn from_reader<Reader: Read + Send + 'a>(reader: Reader) -> Self {
        Self::with_source(ParallelSource::Reader(Box::new(reader)))
    }

    /// Sets the number of worker threads.
    ///
    /// Single-frame zstd inputs (and plain gzip with the `rapidgzip` feature) are also
    /// decompressed with this many threads, on top of the workers: the two stages wait
    /// for each other, so about `threads` threads run at a time.
    #[inline]
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    /// Sets the number of chunks to split the input into, for work stealing.
    ///
    /// Defaults to `threads * 4` (`threads` for BGZF and multi-frame zstd).
    /// More chunks balance uneven work better, fewer chunks cost less overhead.
    ///
    /// Ignored with one thread, and on streams (`from_reader`, plain gzip, single-frame zstd)
    /// which are cut in chunks of 4 MiB.
    #[inline]
    pub fn chunks(mut self, num_chunks: usize) -> Self {
        self.chunks = Some(num_chunks.max(1));
        self
    }

    /// Reads a [`from_file`](Self::from_file) input without the page cache, with `O_DIRECT`
    /// (Linux only, ignored elsewhere, on other inputs, and on file systems without direct I/O).
    ///
    /// Useful when the page cache counts against a memory limit, as in a Slurm job with a memory
    /// cgroup: reading files larger than the limit then stalls on memory reclaim. Also faster on
    /// files not yet in the page cache when the disk outpaces it (fast NVMe), and uses less CPU.
    /// Off by default, since a file already in the page cache is then read from disk again.
    #[inline]
    pub const fn bypass_page_cache(mut self, bypass: bool) -> Self {
        self.bypass_page_cache = bypass;
        self
    }

    /// Executes parallel processing across worker threads.
    ///
    /// Distributes chunks of the input to worker threads and allows the caller
    /// to drive the record loop directly on each worker chunk's [`FastxParser`].
    /// The closure can return `()` (infallible) or `Result<()>` (enabling `event?;` error propagation).
    ///
    /// If any worker thread encounters an error, sibling worker threads abort early
    /// and the error is returned to the caller.
    ///
    /// # Examples
    ///
    /// Simple record iteration with error propagation:
    /// ```rust,no_run
    /// use helicase::config::*;
    /// use helicase::*;
    ///
    /// const CONFIG: Config = ParserOptions::default().config();
    ///
    /// # fn main() -> std::io::Result<()> {
    /// ParallelFastxParser::<CONFIG>::from_file("reads.fastq")?
    ///     .threads(8)
    ///     .for_each(|mut parser| {
    ///         while let Some(event) = parser.next() {
    ///             event?;
    ///             let header = parser.get_header();
    ///             let seq = parser.get_dna_string();
    ///             // process record...
    ///         }
    ///         Ok(())
    ///     })?;
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// Collecting per-record lengths into a shared thread-safe buffer:
    /// ```rust,no_run
    /// use helicase::config::*;
    /// use helicase::*;
    /// use std::sync::Mutex;
    ///
    /// const CONFIG: Config = ParserOptions::default().ignore_headers().config();
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let dest = Mutex::new(Vec::new());
    ///
    /// ParallelFastxParser::<CONFIG>::from_file("reads.fastq")?
    ///     .threads(8)
    ///     .for_each(|mut parser| {
    ///         let mut local = Vec::new();
    ///         while let Some(event) = parser.next() {
    ///             event?;
    ///             local.push(parser.get_dna_len());
    ///         }
    ///         dest.lock().unwrap().extend(local);
    ///         Ok(())
    ///     })?;
    /// # Ok(())
    /// # }
    /// ```
    pub fn for_each<Process, Res>(self, process: Process) -> Result<()>
    where
        Res: ParallelResult,
        Process: Fn(FastxParser<'_, CONFIG>) -> Res + Sync,
    {
        self.for_each_with(|| (), |(), parser| process(parser))
            .map(drop)
    }

    /// Executes parallel processing across worker threads with a state per thread, and returns the states.
    ///
    /// `init` creates the state of each worker thread, and `process` parses each chunk of the input
    /// into the state of its thread, as in [`for_each`](Self::for_each).
    /// Returns one state per worker thread: between 1 and `threads` states, fewer on small inputs,
    /// and a state is left as created if its thread got no records.
    /// Which records end up in which state changes between runs, so only a merge that does not
    /// depend on the order (sum, union, counts) gives a stable result.
    ///
    /// If any worker thread encounters an error, sibling worker threads abort early and the error
    /// is returned to the caller.
    ///
    /// # Examples
    ///
    /// Counting records and bases:
    /// ```rust,no_run
    /// use helicase::config::*;
    /// use helicase::*;
    ///
    /// const CONFIG: Config = ParserOptions::default().ignore_headers().config();
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let counts = ParallelFastxParser::<CONFIG>::from_file("reads.fastq")?
    ///     .threads(8)
    ///     .for_each_with(
    ///         || (0, 0),
    ///         |(records, len), mut parser| {
    ///             while let Some(event) = parser.next() {
    ///                 event?;
    ///                 *records += 1;
    ///                 *len += parser.get_dna_len();
    ///             }
    ///             Ok(())
    ///         },
    ///     )?;
    /// let records: usize = counts.iter().map(|c| c.0).sum();
    /// let len: usize = counts.iter().map(|c| c.1).sum();
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// Mapping headers to sequence lengths, with one table per worker thread:
    /// ```rust,no_run
    /// use helicase::config::*;
    /// use helicase::*;
    /// use std::collections::HashMap;
    ///
    /// const CONFIG: Config = ParserOptions::default().config();
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let tables = ParallelFastxParser::<CONFIG>::from_file("reads.fastq")?
    ///     .threads(8)
    ///     .for_each_with(HashMap::new, |table, mut parser| {
    ///         while let Some(event) = parser.next() {
    ///             event?;
    ///             let header = String::from_utf8_lossy(parser.get_header()).into_owned();
    ///             table.insert(header, parser.get_dna_len());
    ///         }
    ///         Ok(())
    ///     })?;
    /// let lengths: HashMap<String, usize> = tables.into_iter().flatten().collect();
    /// # Ok(())
    /// # }
    /// ```
    pub fn for_each_with<State, Init, Process, Res>(
        self,
        init: Init,
        process: Process,
    ) -> Result<Vec<State>>
    where
        State: Send,
        Init: Fn() -> State + Sync,
        Res: ParallelResult,
        Process: Fn(&mut State, FastxParser<'_, CONFIG>) -> Res + Sync,
    {
        Job {
            init: |_| init(),
            process: |state: &mut State, _, parser: FastxParser<'_, CONFIG>| {
                process(state, parser).into_result()
            },
            finish: |state| Ok(state),
        }
        .run(self)
    }

    /// Executes parallel processing across worker threads, merging the results of the chunks with `reduce`.
    ///
    /// Creates a state per chunk, [`for_each_with`](Self::for_each_with) keeps one per thread instead.
    #[deprecated(
        since = "1.2.0",
        note = "use `for_each_with`, which keeps one state per thread instead of one per chunk"
    )]
    pub fn reduce<State, Process, Reduce>(self, process: Process, reduce: Reduce) -> Result<State>
    where
        State: Send + Default,
        Process: Fn(FastxParser<'_, CONFIG>) -> Result<State> + Sync,
        Reduce: Fn(State, State) -> State + Sync,
    {
        let states = self.for_each_with(
            || None,
            |acc: &mut Option<State>, parser| {
                let res = process(parser)?;
                *acc = Some(match acc.take() {
                    Some(acc) => reduce(acc, res),
                    None => res,
                });
                Ok(())
            },
        )?;
        Ok(states
            .into_iter()
            .flatten()
            .reduce(reduce)
            .unwrap_or_default())
    }

    /// Executes parallel processing across worker threads using a Paraseq [`ParallelProcessor`](paraseq::parallel::ParallelProcessor).
    ///
    /// Drives worker threads via Helicase's lock-free work-stealing engine, passing each
    /// record as a zero-copy [`paraseq::Record`] reference into [`process_record`](paraseq::parallel::ParallelProcessor::process_record).
    /// A chunk (at most 16 MiB of input) is a batch: after its last record, a worker calls
    /// [`on_batch_complete`](paraseq::parallel::ParallelProcessor::on_batch_complete).
    /// [`set_thread_id`](paraseq::parallel::ParallelProcessor::set_thread_id) receives the index of the worker thread (below `threads`),
    /// and [`on_thread_complete`](paraseq::parallel::ParallelProcessor::on_thread_complete) is called once per thread upon worker exit.
    ///
    /// If the processor requests ordering via [`requires_ordering`](paraseq::parallel::ParallelProcessor::requires_ordering)
    /// (or is wrapped in [`Ordered`](paraseq::parallel::Ordered)), batches are committed in stream order.
    #[cfg(feature = "paraseq")]
    pub fn process_parallel<P>(mut self, processor: &mut P) -> Result<()>
    where
        P: for<'b, 'c> paraseq::parallel::ParallelProcessor<&'b FastxParser<'c, CONFIG>> + Sync,
    {
        self.max_chunk_len = PARASEQ_MAX_CHUNK_LEN;
        let order_gate = processor.requires_ordering().then(OrderGate::new);
        let gate = order_gate.as_ref();
        let processor = &*processor;
        let to_io_error = |e: paraseq::Error| std::io::Error::other(e.to_string());
        Job {
            init: |worker_id| {
                let mut processor = processor.clone();
                processor.set_thread_id(worker_id);
                ParaseqWorker { processor, gate }
            },
            process: |worker: &mut ParaseqWorker<P>,
                      ticket,
                      mut parser: FastxParser<'_, CONFIG>| {
                let mut empty = true;
                while let Some(event) = parser.next() {
                    event?;
                    worker
                        .processor
                        .process_record(&parser)
                        .map_err(to_io_error)?;
                    empty = false;
                }
                if let Some(gate) = gate {
                    gate.wait_turn(ticket);
                }
                if !empty {
                    worker.processor.on_batch_complete().map_err(to_io_error)?;
                }
                if let Some(gate) = gate {
                    gate.advance(ticket);
                }
                Ok(())
            },
            finish: |mut worker: ParaseqWorker<P>| {
                worker.processor.on_thread_complete().map_err(to_io_error)?;
                worker.gate = None;
                Ok(())
            },
        }
        .run(self)
        .map(drop)
    }
}
