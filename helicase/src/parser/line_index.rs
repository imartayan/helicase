use crate::config::Config;
use crate::lexer::SCAN_MODE_HEADER;
use crate::simd::extract_bitmask;
use alloc::vec::Vec;

// Short records are parsed from an index of line feeds instead of the block state machine,
// once enough consecutive records are shorter than `MAX_RECORD_LEN`. Positions are global,
// the index covers the current buffer of the input, starting at `offset`.
const MAX_RECORD_LEN: usize = 1024;
const MIN_SHORT_RECORDS: usize = 16;
const WINDOW_BLOCKS: usize = 64;
const MAX_SCAN: usize = 4096;
const LINE_FEEDS_ONLY: Config = 0;

#[cfg(test)]
thread_local! {
    // Lets tests parse with the block state machine only, as a reference.
    static DISABLED: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

#[cfg(all(test, feature = "std"))]
fn without_index<T>(f: impl FnOnce() -> T) -> T {
    DISABLED.set(true);
    let res = f();
    DISABLED.set(false);
    res
}

#[derive(Default)]
pub struct LineIndex {
    pub active: bool,
    pub next_start: usize,
    short_records: usize,
    // Entries that gave no record double the streak needed for the next one.
    backoff: u32,
    consumed: bool,
    // The last refill stopped at the end of the buffer, not at `MAX_SCAN`.
    at_buffer_end: bool,
    scan_pos: usize,
    line_feeds: Vec<usize>,
    head: usize,
    len: usize,
}

impl LineIndex {
    // The next `N` line feeds from `next_start`, if they are within `MAX_SCAN` bytes
    // and before the last block of the buffer.
    #[inline(always)]
    pub fn peek<const N: usize>(&mut self, data: &[u8], offset: usize) -> Option<[usize; N]> {
        if self.len - self.head < N && !self.refill::<N>(data, offset) {
            return None;
        }
        debug_assert!(self.head + N <= self.len && self.len <= self.line_feeds.len());
        // Safety: `self.head + N <= self.len <= self.line_feeds.len()` from the check above.
        Some(unsafe { *(self.line_feeds.as_ptr().add(self.head) as *const [usize; N]) })
    }

    #[inline(always)]
    pub const fn consume<const N: usize>(&mut self, next_start: usize) {
        self.head += N;
        self.next_start = next_start;
        self.consumed = true;
    }

    #[inline(never)]
    fn refill<const N: usize>(&mut self, data: &[u8], offset: usize) -> bool {
        let mut len = self.len - self.head;
        let out = self.line_feeds.as_mut_ptr();
        // `len < N` (at most 3 entries): copy inline instead of calling `memmove`.
        for i in 0..len {
            unsafe { *out.add(i) = *out.add(self.head + i) };
        }
        self.head = 0;
        let scan_limit = scan_end(data);
        let buffer_end = offset + scan_limit;
        let end = buffer_end.min(self.next_start + MAX_SCAN);
        let mut pos = self.scan_pos;
        debug_assert!(self.line_feeds.len() >= 64 * WINDOW_BLOCKS + N - 1);
        while len < N && pos < end {
            let stop = (pos + 64 * WINDOW_BLOCKS).min(end);
            while pos < stop {
                let rel = pos - offset;
                debug_assert!(rel + 64 <= data.len());
                let block = unsafe { data.get_unchecked(rel..rel + 64) };
                let line_feeds =
                    extract_bitmask::<LINE_FEEDS_ONLY, SCAN_MODE_HEADER>(block).line_feeds;
                len = unsafe { push_line_feeds(out, len, pos, line_feeds) };
                pos += 64;
            }
        }
        self.at_buffer_end = pos >= buffer_end;
        self.scan_pos = pos;
        self.len = len;
        len >= N
    }

    // Called after the block parser emitted a record from `record_start` to `next_start`.
    #[inline(always)]
    pub fn record_parsed(
        &mut self,
        data: &[u8],
        offset: usize,
        record_start: usize,
        next_start: usize,
    ) {
        #[cfg(test)]
        if DISABLED.get() {
            return;
        }
        if next_start - record_start > MAX_RECORD_LEN {
            self.short_records = 0;
        } else {
            self.short_records += 1;
            if self.short_records >= MIN_SHORT_RECORDS << self.backoff {
                self.activate(data, offset, next_start);
            }
        }
    }

    // Out of line to keep the block parser small.
    #[inline(never)]
    fn activate(&mut self, data: &[u8], offset: usize, next_start: usize) {
        let block_start = next_start & !63;
        if block_start < offset || block_start >= offset + scan_end(data) {
            return;
        }
        self.active = true;
        self.consumed = false;
        self.next_start = next_start;
        self.line_feeds.resize(64 * WINDOW_BLOCKS + 64 + 3, 0);
        let line_feeds = scan_block(data, block_start - offset) & (!0 << (next_start % 64));
        self.head = 0;
        self.len =
            unsafe { push_line_feeds(self.line_feeds.as_mut_ptr(), 0, block_start, line_feeds) };
        self.scan_pos = block_start + 64;
    }

    // Keeps `short_records` intact across a single-record fallback (e.g. a non-ACTG base
    // in an otherwise normal short record) so the index resumes on the next record.
    #[inline(always)]
    pub const fn keep_streak(&mut self) {
        self.at_buffer_end = true;
    }

    // Returns where the block parser resumes. After a record crossing the end of the buffer,
    // the index resumes with the next short record.
    #[inline(always)]
    pub fn deactivate(&mut self) -> usize {
        self.active = false;
        if !self.at_buffer_end {
            self.short_records = 0;
        }
        self.backoff = if self.consumed {
            0
        } else {
            (self.backoff + 1).min(16)
        };
        self.next_start
    }
}

// The last block is never indexed: the block parser handles the end of the buffer.
#[inline(always)]
const fn scan_end(data: &[u8]) -> usize {
    data.len().saturating_sub(1) & !63
}

#[inline(always)]
pub(super) fn scan_block(data: &[u8], pos: usize) -> u64 {
    extract_bitmask::<LINE_FEEDS_ONLY, SCAN_MODE_HEADER>(&data[pos..pos + 64]).line_feeds
}

#[inline(always)]
unsafe fn push_line_feeds(
    out: *mut usize,
    mut len: usize,
    pos: usize,
    mut line_feeds: u64,
) -> usize {
    while line_feeds != 0 {
        unsafe { *out.add(len) = pos + line_feeds.trailing_zeros() as usize };
        line_feeds &= line_feeds - 1;
        len += 1;
    }
    len
}

#[cfg(all(test, feature = "std"))]
mod tests;
