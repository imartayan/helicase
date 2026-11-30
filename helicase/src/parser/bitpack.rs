use crate::config::{advanced::*, *};
use crate::dna_format::{BitMask, ColumnarDNA, PackedDNA};
use crate::lexer::Chunk;
#[cfg(target_feature = "neon")]
use crate::simd::all_actg_len;
use crate::simd::extract_dna_bitmask;

/// Unified container managing on-the-fly 2-bit bitpacking representations
/// across FASTA and FASTQ parsers.
#[derive(Default)]
pub struct DnaBitpackers {
    pub packed: PackedDNA,
    pub columnar: ColumnarDNA,
    pub mask_non_actg: BitMask,
    pub mask_n: BitMask,
}

impl DnaBitpackers {
    #[inline(always)]
    pub fn new() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn clear<const CONFIG: Config>(&mut self) {
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed.clear();
        }
        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            self.columnar.clear();
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
            self.mask_non_actg.clear();
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_N) {
            self.mask_n.clear();
        }
    }

    #[inline(always)]
    pub fn pad<const CONFIG: Config>(&mut self) {
        #[cfg(feature = "packed-seq")]
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed.pad();
        }
    }

    #[inline(always)]
    pub fn pop_base<const CONFIG: Config>(&mut self) {
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed.pop_base();
        }
        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            self.columnar.pop_base();
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
            self.mask_non_actg.pop_base();
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_N) {
            self.mask_n.pop_base();
        }
    }

    #[inline(always)]
    pub fn reserve<const CONFIG: Config>(&mut self, additional: usize) {
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed.reserve(additional);
        }
        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            self.columnar.reserve(additional);
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
            self.mask_non_actg.reserve(additional);
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_N) {
            self.mask_n.reserve(additional);
        }
    }

    #[inline(always)]
    pub fn append_block_from<const CONFIG: Config>(&mut self, block: &Chunk) {
        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            self.columnar.append_full(block.high_bit, block.low_bit);
        }
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed.append_full(block.two_bits);
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
            self.mask_non_actg.append_full(block.mask_non_actg);
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_N) {
            self.mask_n.append_full(block.mask_n);
        }
    }

    #[inline(always)]
    pub fn append_range_from<const CONFIG: Config>(
        &mut self,
        block: &Chunk,
        start: usize,
        len: usize,
    ) {
        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            self.columnar
                .append(block.high_bit >> start, block.low_bit >> start, len);
        }
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed.append(block.two_bits >> (2 * start), len);
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
            self.mask_non_actg.append(block.mask_non_actg >> start, len);
        }
        if flag_is_set(CONFIG, COMPUTE_MASK_N) {
            self.mask_n.append(block.mask_n >> start, len);
        }
    }

    #[inline(always)]
    fn pack_run<const CONFIG: Config>(
        &mut self,
        data: &[u8],
        q: usize,
        rem_len: usize,
    ) -> (usize, bool) {
        let (count, rem_valid) = if flag_is_set(CONFIG, SPLIT_NON_ACTG) {
            actg_prefix_blocks(data, q, rem_len)
        } else {
            (q, true)
        };
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            self.packed
                .pack_blocks::<COMPUTE_DNA_PACKED>(data, 0, count);
        }
        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            for k in 0..count {
                let m = extract_dna_bitmask::<COMPUTE_DNA_COLUMNAR>(&data[64 * k..64 * (k + 1)]);
                self.columnar.append_full(m.high_bit, m.low_bit);
            }
        }
        (
            self.pack_blocks_checked::<CONFIG>(data, count, q),
            rem_valid,
        )
    }

    #[inline(always)]
    fn pack_blocks_checked<const CONFIG: Config>(
        &mut self,
        data: &[u8],
        start: usize,
        q: usize,
    ) -> usize {
        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED)
            && flag_is_not_set(
                CONFIG,
                COMPUTE_DNA_COLUMNAR | COMPUTE_MASK_NON_ACTG | COMPUTE_MASK_N,
            )
        {
            return self.packed.pack_blocks::<CONFIG>(data, start, q);
        }
        for k in start..q {
            let m = extract_dna_bitmask::<CONFIG>(&data[64 * k..64 * (k + 1)]);
            if flag_is_set(CONFIG, SPLIT_NON_ACTG) && m.is_dna != !0 {
                return k;
            }
            if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
                self.packed.append_full(m.two_bits);
            }
            if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
                self.columnar.append_full(m.high_bit, m.low_bit);
            }
            if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
                self.mask_non_actg.append_full(m.mask_non_actg);
            }
            if flag_is_set(CONFIG, COMPUTE_MASK_N) {
                self.mask_n.append_full(m.mask_n);
            }
        }
        q
    }

    /// Bulk packs a contiguous slice of pure DNA bases into the active bitpackers.
    ///
    /// Returns the number of bytes processed. If `SPLIT_NON_ACTG` is enabled and
    /// a non-ACTG character is found, it stops early and returns the bytes processed
    /// up to the non-ACTG boundary.
    #[inline(always)]
    pub fn pack_contiguous<const CONFIG: Config>(&mut self, data: &[u8], rem_len: usize) -> usize {
        let need_packed = flag_is_set(CONFIG, COMPUTE_DNA_PACKED);
        let need_columnar = flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR);
        let need_mask_non_actg = flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG);
        let need_mask_n = flag_is_set(CONFIG, COMPUTE_MASK_N);
        let is_keep = flag_is_not_set(CONFIG, SPLIT_NON_ACTG);

        if !need_packed && !need_columnar && !need_mask_non_actg && !need_mask_n && is_keep {
            return rem_len;
        }

        self.reserve::<CONFIG>(rem_len);

        let q = rem_len / 64;
        let r = rem_len % 64;
        let mut curr_pos = 0;

        let (processed_blocks, rem_valid) = if !need_mask_non_actg && !need_mask_n {
            self.pack_run::<CONFIG>(data, q, rem_len)
        } else {
            (self.pack_blocks_checked::<CONFIG>(data, 0, q), false)
        };

        if processed_blocks < q {
            return 64 * processed_blocks;
        }

        curr_pos += 64 * q;

        if r > 0 {
            let rem_data = &data[curr_pos..curr_pos + r];
            let m = if rem_valid {
                const PURE_PACKED: Config = COMPUTE_DNA_PACKED;
                const PURE_COL: Config = COMPUTE_DNA_COLUMNAR;
                const PURE_BOTH: Config = COMPUTE_DNA_PACKED | COMPUTE_DNA_COLUMNAR;
                let extract = if need_packed && need_columnar {
                    extract_dna_bitmask::<PURE_BOTH>
                } else if need_packed {
                    extract_dna_bitmask::<PURE_PACKED>
                } else {
                    extract_dna_bitmask::<PURE_COL>
                };
                if curr_pos + 64 <= data.len() {
                    extract(&data[curr_pos..curr_pos + 64])
                } else {
                    let mut tmp = [b'A'; 64];
                    tmp[..r].copy_from_slice(rem_data);
                    extract(&tmp)
                }
            } else if curr_pos + 64 <= data.len() {
                extract_dna_bitmask::<CONFIG>(&data[curr_pos..curr_pos + 64])
            } else {
                let mut tmp = [b'A'; 64];
                tmp[..r].copy_from_slice(rem_data);
                extract_dna_bitmask::<CONFIG>(&tmp)
            };

            let r_mask = (1u64 << r) - 1;
            if !rem_valid && !is_keep && (m.is_dna & r_mask) != r_mask {
                return curr_pos;
            }

            if need_packed {
                self.packed.append(m.two_bits, r);
            }
            if need_columnar {
                self.columnar
                    .append(m.high_bit & r_mask, m.low_bit & r_mask, r);
            }
            if need_mask_non_actg {
                self.mask_non_actg.append(m.mask_non_actg & r_mask, r);
            }
            if need_mask_n {
                self.mask_n.append(m.mask_n & r_mask, r);
            }
            curr_pos += r;
        }

        curr_pos
    }
}

// Without a dedicated kernel, validating ahead is an extra pass over cheap per-block checks:
// the blocks are only checked while packing.
#[cfg(not(target_feature = "neon"))]
#[inline(always)]
const fn actg_prefix_blocks(_data: &[u8], _q: usize, _rem_len: usize) -> (usize, bool) {
    (0, false)
}

#[cfg(target_feature = "neon")]
#[inline(always)]
fn actg_prefix_blocks(data: &[u8], q: usize, rem_len: usize) -> (usize, bool) {
    let mut n = 0;
    while n + 4 <= q {
        if !all_actg_len(&data[64 * n..], 256) {
            return (n, false);
        }
        n += 4;
    }
    let tail_len = rem_len - 64 * n;
    if tail_len == 0 || (tail_len >= 16 && all_actg_len(&data[64 * n..], tail_len)) {
        (q, true)
    } else {
        (n, false)
    }
}
