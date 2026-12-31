# Changelog

<!-- next-header -->
## [Unreleased]

- Speed up wrapped FASTA at line width 64 (and 63-64 with CRLF) by using the 4-line batch copy (up to 2.8× faster).
- Speed up `ParallelFastxParser` on long records: each chunk window is scanned once for a record start, and worker threads reuse their DNA buffer across chunks.
- Speed up FASTA parsing with headers on long records from files and readers, which no longer keeps the whole record in memory (+40%, half the memory).
- `ParallelFastxParser` streams FASTA records longer than a chunk to one worker on plain gzip, single-frame zstd and `from_reader` inputs (up to +55% on chromosome-scale records, 2-5× less memory).
- Add `ParallelFastxParser::bypass_page_cache` to read `from_file` inputs with `O_DIRECT` on Linux (#7): nothing is left in the page cache, which helps jobs whose memory limit counts it (Slurm memory cgroups), and cold reads from fast NVMe are 1.7-2.2× faster. Off by default, since a file already in the page cache is read from disk again (3-15× slower).
- Fix `ParallelFastxParser::from_file` reading a stale file when a BGZF or multi-frame zstd file was replaced between runs.

## 1.4.0

- Add optional `rapidgzip` feature (enables `gz`) for parallel decompression of plain gzip files in `ParallelFastxParser` using `rapidgzip-core`.
- Allow parallel BGZF decoding without a trailing empty BGZF EOF marker (#6).
- Speed up `split_non_actg` and `skip_non_actg` bitpacking by using the line index (including on N-containing reads).
- Speed up SIMD bitpacking (`PackedDNA` and `ColumnarDNA`), 4-line batched wrapped FASTA parsing, and `FastxParser` dispatch on slice and file inputs.
- Reduce allocation and I/O overhead in `ParallelFastxParser` by skipping redundant `BufReader`/compression detection on uncompressed and frame chunks, reusing per-worker decoders and buffers across chunks (#8), and speeding up FASTA boundary scanning and buffer reuse on long records.
- Bump `sirocco` to 0.4 and `zefiro` to 1.1.
- Fix `FastqParser` indexed mode when quality or DNA chunks are enabled.

## 1.3.0

- `FastaParser` and `FastqParser` have their own constructors (`from_file`, `from_slice`...), the `From*` input traits are deprecated.
- `from_file_mmap` transparently decompresses with `FastxParser` and `ParallelFastxParser`.
- `ParallelFastxParser::from_file` no longer memory-maps compressed files, and is ~10% faster on BGZF.
- Switch `zstd` decompression to `zefiro` (pure Rust, ~10% faster)
- `ParallelFastxParser` now decodes single-frame zstd in parallel (up to 2.4× faster).

## 1.2.0

- `ParallelFastxParser` now uses all its threads on plain gzip, single-frame zstd and `from_reader` inputs: one thread decompresses while the workers parse the chunks.
- `process_parallel` now supports ordered batch completion (`requires_ordering`, `Ordered`), calls `set_thread_id` and `on_thread_complete` once per worker thread, and `on_batch_complete` after each chunk.
- `ParallelFastxParser::for_each_with` keeps a state per worker thread and returns these states, e.g. for k-mer tables.
- `ParallelFastxParser::reduce` is deprecated in favor of `for_each_with`, since it creates a state per chunk.
- `ParallelFastxParser::chunks` now applies to slices, mmap, BGZF and multi-frame zstd, not only uncompressed files.

## 1.1.0

Helicase is now usable in WebAssembly and without `std`.

API changes:
- internal input methods are now private
- DNA containers now count in bases: `with_capacity` and `capacity` used 64-bit words, `PackedDNA::append` used a number of bits
- `append_block` is renamed `append_full`

### What's New

- Add support for `no_std`
- Add support for simd128 (WASM)
- `ParserOptions::merge_records` to append the DNA of each record to the previous ones
- `Format::find_record_start` to split inputs at record boundaries (e.g. for WASM workers)
- Show feature requirements on gated items in the documentation
- Document all public items

## 1.0.0

On file inputs, the single-threaded parser is now 1.1-4× faster than needletail, while the new multi-threaded parser is 3-6× faster than paraseq using 4 threads.

Breaking change: parsers now yield `Result<Event, parser::Error>` (instead of `Event`), enabling standard `?` error propagation.

### What's New

- Built-in multi-threaded parser (`ParallelFastxParser`) with multiple readers.
- Streaming multi-reader BGZF (`.gz`) and multi-frame Zstandard (`.zst`) parallel decompression with constant memory (~2 MB).
- Accelerated 2-bit bitpacking (`PackedDNA` and `ColumnarDNA`) for contiguous reads and multiline sequences.
- AVX-512 vector kernel for 512-bit scanning on supported x86 CPUs.
- Zero-overhead CRLF (`\r\n`) line ending support for Windows.
- `reject_non_actg` option, returning an `ErrorKind::InvalidBase` error at the first non-ACTG base.
- `swap_dna_packed`, `swap_dna_columnar`, `swap_mask_non_actg`, `swap_mask_n` and `swap_packed_seq_vec` to get the current sequence without allocating and reuse the given buffer.
- Calling a `FastxParser` getter disabled by the config (e.g. `get_header` with `ignore_headers`) is now a compile-time error.
- `FastxParser` is `Send`.
- Needletail and paraseq migration helpers.

## 0.2.0

- Bump `packed-seq` to 5.0, associated types are incompatible with the previous version.
- Breaking change: `ParserOptions::dna_packed`/`dna_columnar`/`and_dna_packed`/`and_dna_columnar`/`split_non_actg` now disable `Record` events when splitting non-ACTG bases to avoid processing each sequence twice. This can be turned back on using `return_record`.

## 0.1.1

- Improve documentation

## 0.1.0

- Initial release
