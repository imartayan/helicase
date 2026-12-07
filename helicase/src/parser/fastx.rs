use super::*;
use crate::config::{advanced::*, *};
use crate::dna_format::*;
use crate::input::*;
use alloc::boxed::Box;

/// A wrapper for [`FastaParser`] / [`FastqParser`] detecting the format at runtime.
/// Configured via [`ParserOptions`].
///
/// # Example
///
/// ```rust,no_run
/// use helicase::*;
///
/// // set the options of the parser (at compile-time)
/// const CONFIG: Config = ParserOptions::default().config();
///
/// # #[cfg(feature = "std")]
/// fn main() -> std::io::Result<()> {
///     let path = "...";
///
///     // create a parser with the desired options
///     let mut parser = FastxParser::<CONFIG>::from_file(&path)?;
///
///     // iterate over records
///     while let Some(event) = parser.next() {
///         event?;
///         let header = parser.get_header();
///         let seq = parser.get_dna_string();
///         // ...
///     }
///     Ok(())
/// }
/// # #[cfg(not(feature = "std"))]
/// # fn main() {}
/// ```
pub struct FastxParser<'a, const CONFIG: Config>(InnerParser<'a, CONFIG>);

enum InnerParser<'a, const CONFIG: Config> {
    FastaSlice(Box<FastaParser<'a, CONFIG, SliceInput<'a>>>),
    FastqSlice(Box<FastqParser<'a, CONFIG, SliceInput<'a>>>),
    #[cfg(feature = "std")]
    FastaFile(Box<FastaParser<'static, CONFIG, FileInput>>),
    #[cfg(feature = "std")]
    FastqFile(Box<FastqParser<'static, CONFIG, FileInput>>),
    Dyn(Box<dyn HelicaseParserIter + Send + 'a>),
}

macro_rules! dispatch {
    ($self:expr, $method:ident $(, $arg:expr)*) => {
        match &$self.0 {
            InnerParser::FastaSlice(p) => p.$method($($arg),*),
            InnerParser::FastqSlice(p) => p.$method($($arg),*),
            #[cfg(feature = "std")]
            InnerParser::FastaFile(p) => p.$method($($arg),*),
            #[cfg(feature = "std")]
            InnerParser::FastqFile(p) => p.$method($($arg),*),
            InnerParser::Dyn(p) => p.$method($($arg),*),
        }
    };
}

macro_rules! dispatch_mut {
    ($self:expr, $method:ident $(, $arg:expr)*) => {
        match &mut $self.0 {
            InnerParser::FastaSlice(p) => p.$method($($arg),*),
            InnerParser::FastqSlice(p) => p.$method($($arg),*),
            #[cfg(feature = "std")]
            InnerParser::FastaFile(p) => p.$method($($arg),*),
            #[cfg(feature = "std")]
            InnerParser::FastqFile(p) => p.$method($($arg),*),
            InnerParser::Dyn(p) => p.$method($($arg),*),
        }
    };
}

impl<'a, const CONFIG: Config> FastxParser<'a, CONFIG> {
    fn detect_format<I: InputData<'a>>(input: &I) -> Result<Format> {
        if input.buffer().is_empty() {
            Ok(Format::Fasta)
        } else {
            Format::try_from_byte(input.first_byte())
        }
    }

    /// Creates a parser reading `slice`, without transparent decompression.
    #[inline(always)]
    pub fn from_slice(slice: &'a [u8]) -> Result<Self> {
        let input = SliceInput::new(slice);
        match Self::detect_format(&input)? {
            Format::Fasta => Ok(Self(InnerParser::FastaSlice(Box::new(FastaParser::new(
                input,
            )?)))),
            Format::Fastq => Ok(Self(InnerParser::FastqSlice(Box::new(FastqParser::new(
                input,
            )?)))),
        }
    }

    fn new<I: InputData<'a> + Send + 'a>(input: I) -> Result<Self> {
        match Self::detect_format(&input)? {
            Format::Fasta => Ok(Self(InnerParser::Dyn(Box::new(
                FastaParser::<CONFIG, I>::new(input)?,
            )))),
            Format::Fastq => Ok(Self(InnerParser::Dyn(Box::new(
                FastqParser::<CONFIG, I>::new(input)?,
            )))),
        }
    }
}

#[cfg(feature = "std")]
impl<'a, const CONFIG: Config> FastxParser<'a, CONFIG> {
    /// Creates a parser reading from `path`, with transparent decompression.
    #[inline(always)]
    pub fn from_file<P: AsRef<std::path::Path>>(path: P) -> Result<Self> {
        let input = FileInput::open(path)?;
        match Self::detect_format(&input)? {
            Format::Fasta => Ok(Self(InnerParser::FastaFile(Box::new(FastaParser::new(
                input,
            )?)))),
            Format::Fastq => Ok(Self(InnerParser::FastqFile(Box::new(FastqParser::new(
                input,
            )?)))),
        }
    }

    /// Creates a parser reading from `reader`, with transparent decompression.
    #[inline(always)]
    pub fn from_reader<R: std::io::Read + Send + 'a>(reader: R) -> Result<Self> {
        Self::new(ReaderInput::new(reader)?)
    }

    /// Creates a parser reading known-uncompressed bytes directly from `reader`,
    /// reusing `buf` across chunks.
    #[inline(always)]
    pub(crate) fn from_raw_reader_with_buf<R: std::io::Read + Send + 'a>(
        reader: R,
        buf: &'a mut Vec<u8>,
    ) -> Result<Self> {
        Self::new(ReaderInput::new_raw_with_buf(reader, buf)?)
    }

    /// Opens a memory-mapped file, with transparent decompression if compressed.
    ///
    /// Memory-maps the file for zero-copy parsing on uncompressed data, and automatically
    /// decompresses compressed inputs (`.gz`, `.bgz`, `.zst`, `.bz2`, `.xz`).
    pub fn from_file_mmap<P: AsRef<std::path::Path>>(path: P) -> Result<Self> {
        let mmap = unsafe { memmap2::Mmap::map(&std::fs::File::open(path)?)? };
        if CompressionFormat::from_bytes(&mmap).is_some() {
            Self::from_reader(std::io::Cursor::new(mmap))
        } else {
            Self::new(MmapInput::from_mmap(mmap))
        }
    }
}

#[allow(deprecated)]
impl<'a, const CONFIG: Config, I: InputData<'a> + Send + 'a> FromInputData<'a, I>
    for FastxParser<'a, CONFIG>
{
    fn from_input(input: I) -> Result<Self> {
        Self::new(input)
    }
}

// Checked at compile time, unlike the inner parsers whose methods are all instantiated by the vtable.
macro_rules! require {
    ($flag:expr, $msg:literal) => {
        const {
            assert!(
                flag_is_set(CONFIG, $flag),
                concat!("Parser config error: ", $msg)
            )
        }
    };
}

impl<const CONFIG: Config> crate::sealed::Sealed for FastxParser<'_, CONFIG> {}

impl<'a, const CONFIG: Config> HelicaseParser for FastxParser<'a, CONFIG> {
    #[inline(always)]
    fn format(&self) -> Format {
        dispatch!(self, format)
    }

    #[inline(always)]
    fn clear_record(&mut self) {
        dispatch_mut!(self, clear_record)
    }

    #[inline(always)]
    fn clear_chunk(&mut self) {
        dispatch_mut!(self, clear_chunk)
    }

    #[inline(always)]
    fn get_header(&self) -> &[u8] {
        require!(COMPUTE_HEADER, "headers are ignored");
        dispatch!(self, get_header)
    }

    #[inline(always)]
    fn get_header_owned(&mut self) -> Vec<u8> {
        require!(COMPUTE_HEADER, "headers are ignored");
        dispatch_mut!(self, get_header_owned)
    }

    #[inline(always)]
    fn get_quality(&self) -> Option<&[u8]> {
        require!(COMPUTE_QUALITY, "quality is ignored");
        dispatch!(self, get_quality)
    }

    #[inline(always)]
    fn get_quality_owned(&mut self) -> Option<Vec<u8>> {
        require!(COMPUTE_QUALITY, "quality is ignored");
        dispatch_mut!(self, get_quality_owned)
    }

    #[inline(always)]
    fn get_dna_string(&self) -> &[u8] {
        require!(COMPUTE_DNA_STRING, "dna_string is not enabled");
        dispatch!(self, get_dna_string)
    }

    #[inline(always)]
    fn get_dna_string_owned(&mut self) -> Vec<u8> {
        require!(COMPUTE_DNA_STRING, "dna_string is not enabled");
        dispatch_mut!(self, get_dna_string_owned)
    }

    #[inline(always)]
    fn get_dna_columnar(&self) -> &ColumnarDNA {
        require!(COMPUTE_DNA_COLUMNAR, "dna_columnar is not enabled");
        dispatch!(self, get_dna_columnar)
    }

    #[inline(always)]
    fn get_dna_columnar_owned(&mut self) -> ColumnarDNA {
        require!(COMPUTE_DNA_COLUMNAR, "dna_columnar is not enabled");
        dispatch_mut!(self, get_dna_columnar_owned)
    }

    #[inline(always)]
    fn swap_dna_columnar(&mut self, other: &mut ColumnarDNA) {
        require!(COMPUTE_DNA_COLUMNAR, "dna_columnar is not enabled");
        dispatch_mut!(self, swap_dna_columnar, other)
    }

    #[inline(always)]
    fn get_dna_packed(&self) -> &PackedDNA {
        require!(COMPUTE_DNA_PACKED, "dna_packed is not enabled");
        dispatch!(self, get_dna_packed)
    }

    #[inline(always)]
    fn get_dna_packed_owned(&mut self) -> PackedDNA {
        require!(COMPUTE_DNA_PACKED, "dna_packed is not enabled");
        dispatch_mut!(self, get_dna_packed_owned)
    }

    #[inline(always)]
    fn swap_dna_packed(&mut self, other: &mut PackedDNA) {
        require!(COMPUTE_DNA_PACKED, "dna_packed is not enabled");
        dispatch_mut!(self, swap_dna_packed, other)
    }

    #[inline(always)]
    fn get_mask_non_actg(&self) -> &BitMask {
        require!(COMPUTE_MASK_NON_ACTG, "mask_non_actg is not enabled");
        dispatch!(self, get_mask_non_actg)
    }

    #[inline(always)]
    fn get_mask_non_actg_owned(&mut self) -> BitMask {
        require!(COMPUTE_MASK_NON_ACTG, "mask_non_actg is not enabled");
        dispatch_mut!(self, get_mask_non_actg_owned)
    }

    #[inline(always)]
    fn swap_mask_non_actg(&mut self, other: &mut BitMask) {
        require!(COMPUTE_MASK_NON_ACTG, "mask_non_actg is not enabled");
        dispatch_mut!(self, swap_mask_non_actg, other)
    }

    #[inline(always)]
    fn get_mask_n(&self) -> &BitMask {
        require!(COMPUTE_MASK_N, "mask_n is not enabled");
        dispatch!(self, get_mask_n)
    }

    #[inline(always)]
    fn get_mask_n_owned(&mut self) -> BitMask {
        require!(COMPUTE_MASK_N, "mask_n is not enabled");
        dispatch_mut!(self, get_mask_n_owned)
    }

    #[inline(always)]
    fn swap_mask_n(&mut self, other: &mut BitMask) {
        require!(COMPUTE_MASK_N, "mask_n is not enabled");
        dispatch_mut!(self, swap_mask_n, other)
    }

    #[inline(always)]
    fn get_dna_len(&self) -> usize {
        const DNA: Config =
            COMPUTE_DNA_LEN | COMPUTE_DNA_STRING | COMPUTE_DNA_COLUMNAR | COMPUTE_DNA_PACKED;
        require!(DNA, "dna is ignored");
        dispatch!(self, get_dna_len)
    }

    #[cfg(feature = "paraseq")]
    #[inline(always)]
    fn record_index(&self) -> u64 {
        dispatch!(self, record_index)
    }
}

impl<'a, const CONFIG: Config> Iterator for FastxParser<'a, CONFIG> {
    type Item = Result<Event>;

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        dispatch_mut!(self, next)
    }
}
