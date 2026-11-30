#![allow(clippy::missing_transmute_annotations)]

use crate::config::{advanced::*, *};
use crate::lexer::*;
use core::arch::x86_64::*;
use core::mem::transmute;

const LINE_FEED: __m256i = unsafe { transmute([b'\n'; 32]) };
const ASCII_N: __m256i = unsafe { transmute([b'N'; 32]) };
// Indexed directly by `v` (pshufb uses low 4 bits and outputs 0 when bit 7 is set):
// A=1, C=3, T=4, G=7; unused slots are 0x20 (bit 5 set), which never matches `v & 0xDF`.
const LUT_ACTG: __m256i = unsafe { transmute(*b" A CT  G         A CT  G        ") };

type Vectors = (__m256i, __m256i);

#[inline(always)]
pub fn load(buf: &[u8]) -> Vectors {
    unsafe {
        let ptr = buf.as_ptr() as *const __m256i;
        (_mm256_loadu_si256(ptr), _mm256_loadu_si256(ptr.add(1)))
    }
}

#[inline(always)]
pub fn line_feeds((v1, v2): Vectors) -> u64 {
    u8_mask(v1, v2, LINE_FEED)
}

#[inline(always)]
pub fn scan_line_feeds(buf: &[u8]) -> u64 {
    line_feeds(load(buf))
}

#[inline(always)]
pub fn bitpack_dna<const CONFIG: Config>((v1, v2): Vectors) -> Bitmask {
    unsafe {
        let mut mask = Bitmask::ALL_DNA;

        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            let (mm_hi_1, mm_lo_1, mm_hi_2, mm_lo_2) = (
                _mm256_movemask_epi8(_mm256_slli_epi16(v1, 5)) as u32 as u64,
                _mm256_movemask_epi8(_mm256_slli_epi16(v1, 6)) as u32 as u64,
                _mm256_movemask_epi8(_mm256_slli_epi16(v2, 5)) as u32 as u64,
                _mm256_movemask_epi8(_mm256_slli_epi16(v2, 6)) as u32 as u64,
            );
            mask.high_bit = mm_hi_1 | (mm_hi_2 << 32);
            mask.low_bit = mm_lo_1 | (mm_lo_2 << 32);
        }

        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            #[cfg(all(target_feature = "bmi2", not(feature = "no-pdep")))]
            {
                let (mm_hi_1, mm_lo_1, mm_hi_2, mm_lo_2) = (
                    _mm256_movemask_epi8(_mm256_slli_epi16(v1, 5)) as u32 as u64,
                    _mm256_movemask_epi8(_mm256_slli_epi16(v1, 6)) as u32 as u64,
                    _mm256_movemask_epi8(_mm256_slli_epi16(v2, 5)) as u32 as u64,
                    _mm256_movemask_epi8(_mm256_slli_epi16(v2, 6)) as u32 as u64,
                );
                let mm_1 =
                    _pdep_u64(mm_hi_1, 0xAAAAAAAAAAAAAAAA) | _pdep_u64(mm_lo_1, 0x5555555555555555);
                let mm_2 =
                    _pdep_u64(mm_hi_2, 0xAAAAAAAAAAAAAAAA) | _pdep_u64(mm_lo_2, 0x5555555555555555);
                mask.two_bits = (mm_1 as u128) | ((mm_2 as u128) << 64);
            }
            #[cfg(any(not(target_feature = "bmi2"), feature = "no-pdep"))]
            {
                // Adapted from https://github.com/Daniel-Liu-c0deb0t/cute-nucleotides/commit/007164bce68f671188fa5c607982fbd306112cb3
                let (iv1, iv2) = (
                    _mm256_permute4x64_epi64(v1, 0xD8),
                    _mm256_permute4x64_epi64(v2, 0xD8),
                );
                let (hi_1, lo_1, hi_2, lo_2) = (
                    _mm256_slli_epi16(iv1, 5),
                    _mm256_slli_epi16(iv1, 6),
                    _mm256_slli_epi16(iv2, 5),
                    _mm256_slli_epi16(iv2, 6),
                );
                let (mm_hi_1, mm_lo_1, mm_hi_2, mm_lo_2) = (
                    _mm256_movemask_epi8(_mm256_unpackhi_epi8(lo_1, hi_1)) as u32 as u64,
                    _mm256_movemask_epi8(_mm256_unpacklo_epi8(lo_1, hi_1)) as u32 as u64,
                    _mm256_movemask_epi8(_mm256_unpackhi_epi8(lo_2, hi_2)) as u32 as u64,
                    _mm256_movemask_epi8(_mm256_unpacklo_epi8(lo_2, hi_2)) as u32 as u64,
                );
                let mm_1 = (mm_hi_1 << 32) | mm_lo_1;
                let mm_2 = (mm_hi_2 << 32) | mm_lo_2;
                mask.two_bits = (mm_1 as u128) | ((mm_2 as u128) << 64);
            }
        }

        if flag_is_set(
            CONFIG,
            SPLIT_NON_ACTG | COMPUTE_MASK_NON_ACTG | COMPUTE_MASK_N,
        ) {
            let mask_upper = _mm256_set1_epi8(0b11011111u8 as i8);
            let uv1 = _mm256_and_si256(v1, mask_upper);
            let uv2 = _mm256_and_si256(v2, mask_upper);

            let mask_actg = movemask_64(
                _mm256_cmpeq_epi8(_mm256_shuffle_epi8(LUT_ACTG, v1), uv1),
                _mm256_cmpeq_epi8(_mm256_shuffle_epi8(LUT_ACTG, v2), uv2),
            );
            if flag_is_set(CONFIG, SPLIT_NON_ACTG) {
                mask.is_dna = mask_actg;
            }
            if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
                mask.mask_non_actg = !mask_actg;
            }
            if flag_is_set(CONFIG, COMPUTE_MASK_N) {
                mask.mask_n = u8_mask(uv1, uv2, ASCII_N);
            }
        }

        mask
    }
}

/// Validates and optionally copies 4 consecutive wrapped FASTA lines (`line_width` in `49..=80`)
/// in a single load pass without per-line `vpmovmskb`.
#[inline(always)]
pub unsafe fn copy_lines_4<const COPY: bool, const WIDE: bool>(
    src: *const u8,
    dst: *mut u8,
    line_width: usize,
    line_stride: usize,
) -> bool {
    unsafe {
        let crlf = line_stride != line_width + 1;
        let nl_off = line_stride - 1;
        for i in 0..4 {
            let p = src.add(i * line_stride);
            if *p == b'>' || *p.add(nl_off) != b'\n' || (crlf && *p.add(line_width) != b'\r') {
                return false;
            }
        }
        let mut or = _mm256_setzero_si256();
        let tail = line_width - 32;
        for i in 0..4 {
            let p = src.add(i * line_stride);
            let q0 = _mm256_loadu_si256(p as *const __m256i);
            let q1 = _mm256_loadu_si256(p.add(if WIDE { 32 } else { tail }) as *const __m256i);
            let q2 = if WIDE {
                _mm256_loadu_si256(p.add(tail) as *const __m256i)
            } else {
                q0
            };
            if COPY {
                let d = dst.add(i * line_width);
                _mm256_storeu_si256(d as *mut __m256i, q0);
                _mm256_storeu_si256(d.add(if WIDE { 32 } else { tail }) as *mut __m256i, q1);
                if WIDE {
                    _mm256_storeu_si256(d.add(tail) as *mut __m256i, q2);
                }
            }
            or = _mm256_or_si256(or, _mm256_cmpeq_epi8(q0, LINE_FEED));
            or = _mm256_or_si256(or, _mm256_cmpeq_epi8(q1, LINE_FEED));
            if WIDE {
                or = _mm256_or_si256(or, _mm256_cmpeq_epi8(q2, LINE_FEED));
            }
        }
        _mm256_testz_si256(or, or) != 0
    }
}

#[inline(always)]
fn movemask_64(v1: __m256i, v2: __m256i) -> u64 {
    unsafe {
        (_mm256_movemask_epi8(v1) as u32 as u64) | ((_mm256_movemask_epi8(v2) as u32 as u64) << 32)
    }
}

#[inline(always)]
pub fn u8_mask(v1: __m256i, v2: __m256i, vc: __m256i) -> u64 {
    unsafe {
        let cmp_c1 = _mm256_cmpeq_epi8(v1, vc);
        let cmp_c2 = _mm256_cmpeq_epi8(v2, vc);
        let a = _mm256_movemask_epi8(cmp_c1) as u32 as u64;
        let b = _mm256_movemask_epi8(cmp_c2) as u32 as u64;
        a | (b << 32)
    }
}
