#![allow(clippy::missing_transmute_annotations)]

use crate::config::{advanced::*, *};
use crate::lexer::*;
use core::arch::x86_64::*;
use core::mem::transmute;

const LINE_FEED: __m512i = unsafe { transmute([b'\n'; 64]) };
const ASCII_N: __m512i = unsafe { transmute([b'N'; 64]) };
const LUT_ACTG: __m512i =
    unsafe { transmute(*b" A CT  G         A CT  G         A CT  G         A CT  G        ") };

#[inline(always)]
pub fn load(buf: &[u8]) -> __m512i {
    unsafe { _mm512_loadu_si512(buf.as_ptr() as *const __m512i) }
}

#[inline(always)]
pub fn line_feeds(v: __m512i) -> u64 {
    u8_mask(v, LINE_FEED)
}

#[inline(always)]
pub fn scan_line_feeds(buf: &[u8]) -> u64 {
    line_feeds(load(buf))
}

#[inline(always)]
pub fn bitpack_dna<const CONFIG: Config>(v: __m512i) -> Bitmask {
    unsafe {
        let mut mask = Bitmask::ALL_DNA;

        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            mask.high_bit = _mm512_movepi8_mask(_mm512_slli_epi16(v, 5));
            mask.low_bit = _mm512_movepi8_mask(_mm512_slli_epi16(v, 6));
        }

        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            #[cfg(all(target_feature = "bmi2", not(feature = "no-pdep")))]
            {
                let hi = _mm512_movepi8_mask(_mm512_slli_epi16(v, 5));
                let lo = _mm512_movepi8_mask(_mm512_slli_epi16(v, 6));
                let mm_1 = _pdep_u64(hi & 0xFFFFFFFF, 0xAAAAAAAAAAAAAAAA)
                    | _pdep_u64(lo & 0xFFFFFFFF, 0x5555555555555555);
                let mm_2 = _pdep_u64(hi >> 32, 0xAAAAAAAAAAAAAAAA)
                    | _pdep_u64(lo >> 32, 0x5555555555555555);
                mask.two_bits = (mm_1 as u128) | ((mm_2 as u128) << 64);
            }
            #[cfg(any(not(target_feature = "bmi2"), feature = "no-pdep"))]
            {
                let iv = _mm512_permutex_epi64::<0xD8>(v);
                let hi = _mm512_slli_epi16(iv, 5);
                let lo = _mm512_slli_epi16(iv, 6);
                let mm_lo = _mm512_movepi8_mask(_mm512_unpacklo_epi8(lo, hi));
                let mm_hi = _mm512_movepi8_mask(_mm512_unpackhi_epi8(lo, hi));
                let mm_1 = ((mm_hi as u32 as u64) << 32) | (mm_lo as u32 as u64);
                let mm_2 = (mm_hi & 0xFFFFFFFF_00000000) | (mm_lo >> 32);
                mask.two_bits = (mm_1 as u128) | ((mm_2 as u128) << 64);
            }
        }

        if flag_is_set(
            CONFIG,
            SPLIT_NON_ACTG | COMPUTE_MASK_NON_ACTG | COMPUTE_MASK_N,
        ) {
            let mask_upper = _mm512_set1_epi8(0b11011111u8 as i8);
            let uv = _mm512_and_si512(v, mask_upper);

            let mask_actg = _mm512_cmpeq_epi8_mask(_mm512_shuffle_epi8(LUT_ACTG, v), uv);
            if flag_is_set(CONFIG, SPLIT_NON_ACTG) {
                mask.is_dna = mask_actg;
            }
            if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
                mask.mask_non_actg = !mask_actg;
            }
            if flag_is_set(CONFIG, COMPUTE_MASK_N) {
                mask.mask_n = u8_mask(uv, ASCII_N);
            }
        }

        mask
    }
}

/// Validates and optionally copies 4 consecutive wrapped FASTA lines (`line_width` in `49..=80`)
/// in a single load pass.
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
        let mut nl_mask = 0u64;
        if WIDE {
            let tail = line_width - 64;
            for i in 0..4 {
                let p = src.add(i * line_stride);
                let q0 = _mm512_loadu_si512(p as *const __m512i);
                let q1 = _mm512_loadu_si512(p.add(tail) as *const __m512i);
                if COPY {
                    let d = dst.add(i * line_width);
                    _mm512_storeu_si512(d as *mut __m512i, q0);
                    _mm512_storeu_si512(d.add(tail) as *mut __m512i, q1);
                }
                nl_mask |=
                    _mm512_cmpeq_epi8_mask(q0, LINE_FEED) | _mm512_cmpeq_epi8_mask(q1, LINE_FEED);
            }
        } else {
            let k = u64::MAX >> (64 - line_width);
            for i in 0..4 {
                let p = src.add(i * line_stride);
                let q0 = _mm512_maskz_loadu_epi8(k, p as *const i8);
                if COPY {
                    _mm512_mask_storeu_epi8(dst.add(i * line_width) as *mut i8, k, q0);
                }
                nl_mask |= _mm512_cmpeq_epi8_mask(q0, LINE_FEED);
            }
        }
        nl_mask == 0
    }
}

#[inline(always)]
pub fn u8_mask(v: __m512i, vc: __m512i) -> u64 {
    unsafe { _mm512_cmpeq_epi8_mask(v, vc) }
}
