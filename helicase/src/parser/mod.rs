//! Parser types and traits.

#[macro_use]
mod macros;
mod bitpack;
mod error;
mod fasta;
mod fastq;
mod fastx;
mod line_index;
#[cfg(feature = "needletail")]
pub(crate) mod needletail_helpers;
#[cfg(feature = "paraseq")]
mod paraseq_traits;
mod traits;

use alloc::vec::Vec;
use core::ops::Range;

pub(crate) use bitpack::*;
pub use error::{Error, ErrorKind};
pub use fasta::*;
pub use fastq::*;
pub use fastx::*;
use line_index::{LineIndex, scan_block};
#[cfg(feature = "needletail")]
pub use needletail_helpers::{NeedletailReader, SequenceRecord};
pub use traits::*;

/// A specialized [`Result`] type for Helicase parser operations.
pub type Result<T> = core::result::Result<T, Error>;

/// Sequence file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// Records starting with `>`.
    Fasta,
    /// Records starting with `@`.
    Fastq,
}

impl Format {
    /// Identifies the format from the initial record character (`>` for FASTA, `@` for FASTQ).
    #[inline]
    pub const fn from_byte(byte: u8) -> Option<Self> {
        match byte {
            b'>' => Some(Self::Fasta),
            b'@' => Some(Self::Fastq),
            _ => None,
        }
    }

    /// Identifies the format from `byte`, returning an [`Error`] if neither FASTA nor FASTQ.
    #[inline]
    pub fn try_from_byte(byte: u8) -> Result<Self> {
        Self::from_byte(byte).ok_or_else(|| Error::invalid_record_start("'>' or '@'", byte))
    }

    /// Returns the index of the first record starting at or after `pos` (always after a newline),
    /// or `None` if there is none or a FASTQ header is cut by the end of `data`.
    pub fn find_record_start(self, data: &[u8], pos: usize) -> Option<usize> {
        match self {
            Self::Fasta => {
                let mut start = pos.max(1);
                while let Some(offset) = memchr::memchr(b'>', data.get(start..)?) {
                    let cand = start + offset;
                    if data[cand - 1] == b'\n' {
                        return Some(cand);
                    }
                    start = cand + 1;
                }
            }
            Self::Fastq => {
                let mut start = pos.saturating_sub(1);
                while let Some(newline) = memchr::memchr(b'\n', data.get(start..)?) {
                    let cand = start + newline + 1;
                    if data.get(cand) == Some(&b'@') && is_fastq_header(&data[cand..])? {
                        return Some(cand);
                    }
                    start = cand;
                }
            }
        }
        None
    }
}

/// Item yielded by the parsers, see [`ParserOptions`](crate::ParserOptions) to choose which ones.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Event {
    /// End of a record, with its byte range in the input.
    Record(Range<usize>),
    /// Run of ACTG bases, with its byte range in the input.
    DnaChunk(Range<usize>),
}

// DNA buffer of dropped parsers, reused by the next parser of a `ParallelFastxParser` worker
// thread so that long wrapped records do not grow a fresh buffer in every chunk. Disabled on
// other threads. Reusing the bitpackers too was not faster.
#[cfg(feature = "std")]
std::thread_local! {
    static REUSED_DNA: core::cell::RefCell<Option<Vec<u8>>> = const { core::cell::RefCell::new(None) };
}

#[cfg(feature = "std")]
pub(crate) fn enable_dna_reuse() {
    REUSED_DNA.with_borrow_mut(|reused| *reused = Some(Vec::new()));
}

// DNA buffer taken from the reused slot, given back when dropped. The `Drop` is on this field and
// not on the parsers, so that their input borrow still ends at their last use.
#[derive(Debug)]
pub(crate) struct DnaBuffer(Vec<u8>);

impl Default for DnaBuffer {
    fn default() -> Self {
        #[cfg(feature = "std")]
        if let Some(dna) = REUSED_DNA.with_borrow_mut(|reused| reused.as_mut().map(core::mem::take))
        {
            return Self(dna);
        }
        Self(Vec::new())
    }
}

impl Drop for DnaBuffer {
    fn drop(&mut self) {
        #[cfg(feature = "std")]
        REUSED_DNA.with_borrow_mut(|reused| {
            if let Some(reused) = reused {
                self.0.clear();
                *reused = core::mem::take(&mut self.0);
            }
        });
    }
}

impl core::ops::Deref for DnaBuffer {
    type Target = Vec<u8>;
    fn deref(&self) -> &Vec<u8> {
        &self.0
    }
}

impl core::ops::DerefMut for DnaBuffer {
    fn deref_mut(&mut self) -> &mut Vec<u8> {
        &mut self.0
    }
}

// A line starting with `@` is a header if the next line does not start with `@` (quality otherwise).
// `None` if `line` ends before the first byte of the next line.
fn is_fastq_header(line: &[u8]) -> Option<bool> {
    let next = memchr::memchr(b'\n', line)? + 1;
    line.get(next).map(|&b| b != b'@')
}
