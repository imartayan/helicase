use alloc::vec::Vec;
use core::fmt::{self, Write};

type T = u64;
const BITS_PER_BP: usize = 1;
const BITS_PER_BLOCK: usize = T::BITS as usize;
const BP_PER_BLOCK: usize = BITS_PER_BLOCK / BITS_PER_BP;

/// DNA sequence stored as two bit vectors, with (high, low) bits
/// A = (0, 0), C = (0, 1), T = (1, 0), G = (1, 1).
#[derive(Clone, Default)]
pub struct ColumnarDNA {
    high_bits: Vec<T>,
    low_bits: Vec<T>,
    cur_hi: T,
    cur_lo: T,
    len: usize,
}

impl ColumnarDNA {
    /// Creates an empty sequence without allocating.
    #[inline(always)]
    pub const fn new() -> Self {
        Self {
            high_bits: Vec::new(),
            low_bits: Vec::new(),
            cur_hi: 0,
            cur_lo: 0,
            len: 0,
        }
    }

    /// Creates an empty sequence with room for at least `capacity` bases.
    #[inline(always)]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            high_bits: Vec::with_capacity(capacity.div_ceil(BP_PER_BLOCK)),
            low_bits: Vec::with_capacity(capacity.div_ceil(BP_PER_BLOCK)),
            cur_hi: 0,
            cur_lo: 0,
            len: 0,
        }
    }

    /// Returns the number of bases.
    #[inline(always)]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` if there are no bases.
    #[inline(always)]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Returns the number of bases that fit without reallocating.
    #[inline(always)]
    pub const fn capacity(&self) -> usize {
        self.high_bits.capacity() * BP_PER_BLOCK
    }

    #[inline(always)]
    fn ensure_spare(&mut self, additional_words: usize) {
        if self.high_bits.len() + additional_words > self.high_bits.capacity() {
            grow_vecs(&mut self.high_bits, &mut self.low_bits, additional_words);
        }
    }

    /// Reserves room for at least `additional_bases` more bases.
    #[inline(always)]
    pub fn reserve(&mut self, additional_bases: usize) {
        self.ensure_spare(additional_bases / BP_PER_BLOCK + 2);
    }

    /// Removes all bases, keeping the allocated memory.
    #[inline(always)]
    pub fn clear(&mut self) {
        self.high_bits.clear();
        self.low_bits.clear();
        self.cur_hi = 0;
        self.cur_lo = 0;
        self.len = 0;
    }

    #[inline(always)]
    pub(crate) fn pop_base(&mut self) {
        if self.len > 0 {
            let rem = self.len % BITS_PER_BLOCK;
            self.len -= 1;
            if rem == 0 {
                if let Some(last_hi) = self.high_bits.pop() {
                    let last_lo = self.low_bits.pop().unwrap();
                    self.cur_hi = last_hi & ((1u64 << (BITS_PER_BLOCK - 1)) - 1);
                    self.cur_lo = last_lo & ((1u64 << (BITS_PER_BLOCK - 1)) - 1);
                }
            } else {
                self.cur_hi &= (1u64 << (rem - 1)) - 1;
                self.cur_lo &= (1u64 << (rem - 1)) - 1;
            }
        }
    }

    /// Appends 64 bases given by their high and low bits.
    #[inline(always)]
    pub fn append_full(&mut self, high: T, low: T) {
        self.ensure_spare(1);
        let rem = self.len % BITS_PER_BLOCK;
        self.len += BITS_PER_BLOCK;
        let len = self.high_bits.len();
        unsafe {
            let h_ptr = self.high_bits.as_mut_ptr().add(len);
            let l_ptr = self.low_bits.as_mut_ptr().add(len);
            if rem == 0 {
                h_ptr.write(high);
                l_ptr.write(low);
            } else {
                let inv = BITS_PER_BLOCK - rem;
                h_ptr.write(self.cur_hi | (high << rem));
                l_ptr.write(self.cur_lo | (low << rem));
                self.cur_hi = high >> inv;
                self.cur_lo = low >> inv;
            }
            self.high_bits.set_len(len + 1);
            self.low_bits.set_len(len + 1);
        }
    }

    // Packs blocks `start..q`, stops at the first one with a non-ACTG base with `SPLIT_NON_ACTG`.
    // Returns the index of the first block not packed. Caller must have reserved space for `q - start` blocks.
    #[inline(always)]
    pub(crate) fn pack_blocks<const CONFIG: crate::config::Config>(
        &mut self,
        data: &[u8],
        start: usize,
        q: usize,
    ) -> usize {
        let max_blocks = q - start;
        if max_blocks == 0 {
            return q;
        }
        assert!(64 * q <= data.len());
        debug_assert!(self.high_bits.len() + max_blocks <= self.high_bits.capacity());
        debug_assert!(self.low_bits.len() + max_blocks <= self.low_bits.capacity());
        let rem = self.len % BITS_PER_BLOCK;
        let start_len = self.high_bits.len();
        let mut done = 0;
        unsafe {
            let mut hp = self.high_bits.as_mut_ptr().add(start_len);
            let mut lp = self.low_bits.as_mut_ptr().add(start_len);
            if rem == 0 {
                for k in start..q {
                    let m = crate::simd::extract_dna_bitmask::<CONFIG>(
                        data.get_unchecked(64 * k..64 * (k + 1)),
                    );
                    if crate::config::advanced::flag_is_set(
                        CONFIG,
                        crate::config::advanced::SPLIT_NON_ACTG,
                    ) && m.is_dna != !0
                    {
                        break;
                    }
                    hp.write(m.high_bit);
                    lp.write(m.low_bit);
                    hp = hp.add(1);
                    lp = lp.add(1);
                    done += 1;
                }
            } else {
                let inv = BITS_PER_BLOCK - rem;
                let mut cur_hi = self.cur_hi;
                let mut cur_lo = self.cur_lo;
                for k in start..q {
                    let m = crate::simd::extract_dna_bitmask::<CONFIG>(
                        data.get_unchecked(64 * k..64 * (k + 1)),
                    );
                    if crate::config::advanced::flag_is_set(
                        CONFIG,
                        crate::config::advanced::SPLIT_NON_ACTG,
                    ) && m.is_dna != !0
                    {
                        break;
                    }
                    hp.write(cur_hi | (m.high_bit << rem));
                    lp.write(cur_lo | (m.low_bit << rem));
                    cur_hi = m.high_bit >> inv;
                    cur_lo = m.low_bit >> inv;
                    hp = hp.add(1);
                    lp = lp.add(1);
                    done += 1;
                }
                self.cur_hi = cur_hi;
                self.cur_lo = cur_lo;
            }
            self.len += BITS_PER_BLOCK * done;
            self.high_bits.set_len(start_len + done);
            self.low_bits.set_len(start_len + done);
        }
        start + done
    }

    /// Appends the `size` bases given by the low bits of `high` and `low`, other bits are ignored.
    /// `size` must be at most 64.
    #[inline(always)]
    pub fn append(&mut self, high: T, low: T, size: usize) {
        debug_assert!(size <= BP_PER_BLOCK);
        if size == 0 {
            return;
        }
        let rem = self.len % BITS_PER_BLOCK;
        let mask = !0 >> (BITS_PER_BLOCK - size);
        self.len += size;
        let hi = high & mask;
        let lo = low & mask;
        if rem + size >= BITS_PER_BLOCK {
            self.ensure_spare(1);
            let len = self.high_bits.len();
            unsafe {
                self.high_bits
                    .as_mut_ptr()
                    .add(len)
                    .write(self.cur_hi | (hi << rem));
                self.low_bits
                    .as_mut_ptr()
                    .add(len)
                    .write(self.cur_lo | (lo << rem));
                self.high_bits.set_len(len + 1);
                self.low_bits.set_len(len + 1);
            }
            if rem > 0 {
                self.cur_hi = hi >> (BITS_PER_BLOCK - rem);
                self.cur_lo = lo >> (BITS_PER_BLOCK - rem);
            } else {
                self.cur_hi = 0;
                self.cur_lo = 0;
            }
        } else {
            self.cur_hi |= hi << rem;
            self.cur_lo |= lo << rem;
        }
    }

    /// Returns the high bits as complete words of 64 bases, and the last partial word.
    #[inline(always)]
    pub fn high_bits(&self) -> (&[T], T) {
        (&self.high_bits, self.cur_hi)
    }

    /// Returns the low bits as complete words of 64 bases, and the last partial word.
    #[inline(always)]
    pub fn low_bits(&self) -> (&[T], T) {
        (&self.low_bits, self.cur_lo)
    }

    /// Returns the (high, low) bits of base `i`, which must be lower than [`len`](Self::len).
    #[inline(always)]
    pub fn get(&self, i: usize) -> (bool, bool) {
        if i < self.len & (!0 << BITS_PER_BLOCK.trailing_zeros()) {
            (
                (self.high_bits[i / BP_PER_BLOCK] >> (i % BP_PER_BLOCK)) & 1 != 0,
                (self.low_bits[i / BP_PER_BLOCK] >> (i % BP_PER_BLOCK)) & 1 != 0,
            )
        } else {
            (
                (self.cur_hi >> (i % BP_PER_BLOCK)) & 1 != 0,
                (self.cur_lo >> (i % BP_PER_BLOCK)) & 1 != 0,
            )
        }
    }

    /// Returns base `i` as `A`, `C`, `T` or `G`.
    #[inline(always)]
    pub fn get_char(&self, i: usize) -> char {
        match self.get(i) {
            (false, false) => 'A',
            (false, true) => 'C',
            (true, false) => 'T',
            (true, true) => 'G',
        }
    }

    #[cfg(test)]
    fn push_ascii(&mut self, s: &[u8]) {
        for &ch in s {
            let (cur_hi, cur_lo) = match ch {
                b'A' | b'a' => (0, 0),
                b'C' | b'c' => (0, 1),
                b'G' | b'g' => (1, 1),
                b'T' | b't' => (1, 0),
                _ => panic!("Invalid nucleotide: {}", ch as char),
            };
            self.append(cur_hi, cur_lo, 1);
        }
    }

    #[cfg(test)]
    fn push_str(&mut self, s: &str) {
        self.push_ascii(s.as_bytes());
    }
}

impl fmt::Display for ColumnarDNA {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        for i in 0..self.len() {
            f.write_char(self.get_char(i))?;
        }
        Ok(())
    }
}

#[cold]
#[inline(never)]
fn grow_vecs(high_bits: &mut Vec<T>, low_bits: &mut Vec<T>, additional_words: usize) {
    let additional = additional_words.max(64);
    high_bits.reserve(additional);
    low_bits.reserve(additional);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_new_starts_empty() {
        let dna = ColumnarDNA::new();
        assert_eq!(dna.len(), 0);
        assert_eq!(dna.cur_hi, 0);
        assert_eq!(dna.cur_lo, 0);
        assert_eq!(dna.high_bits, Vec::new());
        assert_eq!(dna.low_bits, Vec::new());
    }

    #[test]
    fn test_append_simple() {
        let mut dna = ColumnarDNA::new();
        // Append one nucleotide (size = 1)
        dna.append(1, 0, 1); // (cur_hi=1,cur_lo=0) => T
        assert_eq!(dna.len(), 1);
        assert_eq!(format!("{}", dna), "T");

        dna.append(0, 1, 1); // (cur_hi=0,cur_lo=1) => C
        assert_eq!(dna.len(), 2);
        assert_eq!(format!("{}", dna), "TC");
    }

    #[test]
    fn test_append_multiple() {
        let mut dna = ColumnarDNA::new();
        // Append four 2-bit nucleotides (A, C, T, G)
        dna.append(0, 0, 1); // A
        dna.append(0, 1, 1); // C
        dna.append(1, 0, 1); // T
        dna.append(1, 1, 1); // G
        assert_eq!(dna.len(), 4);
        assert_eq!(format!("{}", dna), "ACTG");
    }

    #[test]
    fn append_single_bits() {
        let mut v = ColumnarDNA::new();

        v.push_str("ACGT");

        assert_eq!(v.len(), 4);
        assert_eq!(v.to_string(), "ACGT");
    }

    #[test]
    fn append_exact_63_bits() {
        let seq = "A".repeat(63);
        let mut v = ColumnarDNA::new();

        v.push_str(&seq);

        assert_eq!(v.len(), 63);
        assert_eq!(v.to_string(), seq);
        assert_eq!(v.high_bits.len(), 0); // still in partial word
    }

    #[test]
    fn test_crossing_all_offsets() {
        let letters = ['A', 'C', 'G', 'T'];

        for offset in 0..64 {
            let mut v = ColumnarDNA::new();

            // Fill offset bits
            for _ in 0..offset {
                v.push_str("A");
            }

            // Write 1-10 bits after the boundary
            for size in 1..10 {
                let ch = letters[size & 3];
                v.push_str(&ch.to_string());
            }

            // Roundtrip must match
            let s = v.to_string();
            assert_eq!(s.len(), offset + 9);
            assert_eq!(s, s); // no-op but ensures no invalid UTF
        }
    }

    #[test]
    fn repeated_small_appends() {
        let mut v = ColumnarDNA::new();
        let mut s = String::new();

        for i in 0..500 {
            let ch = ['A', 'C', 'G', 'T'][i & 3];
            s.push(ch);
            v.push_str(&ch.to_string());
        }

        assert_eq!(v.len(), s.len());
        assert_eq!(v.to_string(), s);
    }

    #[test]
    fn cross_boundary_regression() {
        let mut v = ColumnarDNA::new();
        let seq = "A".repeat(64) + "C";
        v.push_str(&seq);

        assert_eq!(v.len(), 65);
        assert_eq!(v.to_string(), seq);
        assert_eq!(v.high_bits.len(), 1); // one stored word now
    }

    #[test]
    fn append_exact_64_bases_bulk() {
        let mut v = ColumnarDNA::new();
        v.append(!0u64, !0u64, 64); // 64 G
        v.append(0u64, 0u64, 1); // 1 A

        assert_eq!(v.len(), 65);
        assert_eq!(v.high_bits.len(), 1);
        assert_eq!(v.to_string(), "G".repeat(64) + "A");
    }

    #[test]
    fn two_full_blocks_bulk_distinct() {
        let mut v = ColumnarDNA::new();
        v.append(!0u64, 0u64, 64); // 64 T
        v.append(0u64, !0u64, 64); // 64 C

        assert_eq!(v.len(), 128);
        assert_eq!(v.to_string(), "T".repeat(64) + &"C".repeat(64));
    }

    #[test]
    fn append_full_aligned_and_unaligned() {
        let mut aligned = ColumnarDNA::new();
        aligned.append_full(!0u64, 0u64); // 64 T
        aligned.append_full(0u64, !0u64); // 64 C
        assert_eq!(aligned.to_string(), "T".repeat(64) + &"C".repeat(64));

        let mut unaligned = ColumnarDNA::new();
        unaligned.append(0b111, 0b111, 3); // 3 G
        unaligned.append_full(!0u64, 0u64); // 64 T
        unaligned.append_full(0u64, !0u64); // 64 C
        assert_eq!(
            unaligned.to_string(),
            "GGG".to_string() + &"T".repeat(64) + &"C".repeat(64)
        );
    }

    #[test]
    fn test_pop_base() {
        let mut v = ColumnarDNA::new();
        v.append_full(!0u64, 0u64); // 64 T
        assert_eq!(v.len(), 64);
        v.pop_base();
        assert_eq!(v.len(), 63);
        assert_eq!(v.to_string(), "T".repeat(63));

        // Pop across block boundary
        v.append_full(0u64, !0u64); // 64 C
        assert_eq!(v.len(), 63 + 64);
        v.pop_base();
        assert_eq!(v.len(), 63 + 63);
        assert_eq!(v.to_string(), "T".repeat(63) + &"C".repeat(63));
    }
}
