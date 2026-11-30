#![allow(clippy::missing_transmute_annotations)]

use crate::config::{advanced::*, *};
use crate::lexer::*;
use core::arch::aarch64::*;
use core::mem::transmute;

const LINE_FEED: uint8x16_t = unsafe { transmute([b'\n'; 16]) };
const ASCII_N: uint8x16_t = unsafe { transmute([b'N'; 16]) };
const UPPERCASE: uint8x16_t = unsafe { transmute([0b11011111u8; 16]) };

// 0xFF at `c ^ 0x40` for c in ACGT, indices >= 32 return 0.
const LUT_ACTG_XOR: uint8x16x2_t = {
    let mut lut = [0u8; 32];
    lut[(b'A' ^ 0x40) as usize] = 0xFF;
    lut[(b'C' ^ 0x40) as usize] = 0xFF;
    lut[(b'G' ^ 0x40) as usize] = 0xFF;
    lut[(b'T' ^ 0x40) as usize] = 0xFF;
    unsafe { transmute(lut) }
};

#[inline(always)]
pub fn load(buf: &[u8]) -> uint8x16x4_t {
    unsafe { vld4q_u8(buf.as_ptr()) }
}

#[inline(always)]
pub fn line_feeds(v: uint8x16x4_t) -> u64 {
    movemask_64(map_8x16x4(v, |v| unsafe { vceqq_u8(v, LINE_FEED) }))
}

// Lower latency than `line_feeds(load(buf))`
#[inline(always)]
pub fn scan_line_feeds(buf: &[u8]) -> u64 {
    unsafe {
        let ptr = buf.as_ptr();
        let q0 = vld1q_u8(ptr);
        let q1 = vld1q_u8(ptr.add(16));
        let q2 = vld1q_u8(ptr.add(32));
        let q3 = vld1q_u8(ptr.add(48));

        let eq0 = vceqq_u8(q0, LINE_FEED);
        let eq1 = vceqq_u8(q1, LINE_FEED);
        let eq2 = vceqq_u8(q2, LINE_FEED);
        let eq3 = vceqq_u8(q3, LINE_FEED);

        movemask_64_contiguous(eq0, eq1, eq2, eq3)
    }
}

#[inline(always)]
pub fn bitpack_dna<const CONFIG: Config>(v: uint8x16x4_t) -> Bitmask {
    unsafe {
        let mut mask = Bitmask::ALL_DNA;

        let shift_5 = if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR | COMPUTE_DNA_PACKED) {
            map_8x16x4(v, |v| vshlq_n_u8::<5>(v))
        } else {
            v
        };

        if flag_is_set(CONFIG, COMPUTE_DNA_COLUMNAR) {
            let shift_6 = map_8x16x4(v, |v| vshlq_n_u8::<6>(v));
            mask.high_bit = movemask_64(shift_5);
            mask.low_bit = movemask_64(shift_6);
        }

        if flag_is_set(CONFIG, COMPUTE_DNA_PACKED) {
            // Inline asm prevents LLVM from folding `(v << 5) >> 2` into `(v << 3) & 0x30`,
            // which breaks `sri` matching and expands 3 instructions into 7 + 2 constants.
            let mut b3 = shift_5.3;
            core::arch::asm!(
                "sri {b3:v}.16b, {b2:v}.16b, #2",
                "sri {b1:v}.16b, {b0:v}.16b, #2",
                "sri {b3:v}.16b, {b1:v}.16b, #4",
                b3 = inout(vreg) b3,
                b2 = in(vreg) shift_5.2,
                b1 = inout(vreg) shift_5.1 => _,
                b0 = in(vreg) shift_5.0,
                options(pure, nomem, nostack),
            );
            mask.two_bits = transmute(b3);
        }

        if flag_is_set(
            CONFIG,
            SPLIT_NON_ACTG | COMPUTE_MASK_NON_ACTG | COMPUTE_MASK_N,
        ) {
            let eq = map_8x16x4(v, |v| actg_mask(v));
            if flag_is_set(CONFIG, SPLIT_NON_ACTG)
                && flag_is_not_set(CONFIG, COMPUTE_MASK_NON_ACTG | COMPUTE_MASK_N)
            {
                let all_and = vandq_u8(vandq_u8(eq.0, eq.1), vandq_u8(eq.2, eq.3));
                if vminvq_u8(all_and) != 0xFF {
                    mask.is_dna = movemask_64_cold(eq.0, eq.1, eq.2, eq.3);
                }
            } else {
                let mask_actg = movemask_64(eq);
                if flag_is_set(CONFIG, SPLIT_NON_ACTG) {
                    mask.is_dna = mask_actg;
                }
                if flag_is_set(CONFIG, COMPUTE_MASK_NON_ACTG) {
                    mask.mask_non_actg = !mask_actg;
                }
                if flag_is_set(CONFIG, COMPUTE_MASK_N) {
                    mask.mask_n =
                        movemask_64(map_8x16x4(v, |v| vceqq_u8(vandq_u8(v, UPPERCASE), ASCII_N)));
                }
            }
        }

        mask
    }
}

#[inline(always)]
pub fn all_actg_len(buf: &[u8], len: usize) -> bool {
    debug_assert!(len >= 16 && len <= buf.len());
    unsafe {
        let ptr = buf.as_ptr();
        let is_actg = |off: usize| actg_mask(vld1q_u8(ptr.add(off)));
        if len <= 32 {
            return vminvq_u8(vandq_u8(is_actg(0), is_actg(len - 16))) == 0xFF;
        }
        if len <= 64 {
            let a = vandq_u8(is_actg(0), is_actg(16));
            let b = vandq_u8(is_actg(len - 32), is_actg(len - 16));
            return vminvq_u8(vandq_u8(a, b)) == 0xFF;
        }
        let mut acc0 = is_actg(0);
        let mut acc1 = is_actg(16);
        let mut acc2 = is_actg(32);
        let mut acc3 = is_actg(48);
        let mut off = 64;
        while off + 64 <= len {
            acc0 = vandq_u8(acc0, is_actg(off));
            acc1 = vandq_u8(acc1, is_actg(off + 16));
            acc2 = vandq_u8(acc2, is_actg(off + 32));
            acc3 = vandq_u8(acc3, is_actg(off + 48));
            off += 64;
        }
        let r = len - off;
        if r > 32 {
            acc0 = vandq_u8(acc0, is_actg(len - 64));
            acc1 = vandq_u8(acc1, is_actg(len - 48));
            acc2 = vandq_u8(acc2, is_actg(len - 32));
            acc3 = vandq_u8(acc3, is_actg(len - 16));
        } else if r > 16 {
            acc0 = vandq_u8(acc0, is_actg(off));
            acc1 = vandq_u8(acc1, is_actg(len - 16));
        } else if r > 0 {
            acc0 = vandq_u8(acc0, is_actg(len - 16));
        }
        let all = vandq_u8(vandq_u8(acc0, acc1), vandq_u8(acc2, acc3));
        vminvq_u8(all) == 0xFF
    }
}

/// Validates and optionally copies 4 consecutive wrapped FASTA lines (`line_width` in `49..=80`)
/// in a single load pass without `movemask_64_contiguous`.
/// Returns `true` if all 4 lines have no embedded `\n`, start with `!= b'>'`, and end with `\n`
/// (and `\r\n` when `line_stride != line_width + 1`).
///
/// # Safety
/// `src` must have at least `4 * line_stride` readable bytes, and when `COPY` is true,
/// `dst` must have at least `4 * line_width` writable bytes.
#[inline(always)]
pub unsafe fn copy_lines_4<const COPY: bool, const WIDE: bool>(
    src: *const u8,
    dst: *mut u8,
    line_width: usize,
    line_stride: usize,
) -> bool {
    // WIDE == false: 49 <= line_width <= 64 (4 overlapping 16B vectors).
    // WIDE == true:  65 <= line_width <= 80 (5 overlapping 16B vectors).
    unsafe {
        let crlf = line_stride != line_width + 1;
        let nl_off = line_stride - 1;
        for i in 0..4 {
            let p = src.add(i * line_stride);
            if *p == b'>' || *p.add(nl_off) != b'\n' || (crlf && *p.add(line_width) != b'\r') {
                return false;
            }
        }
        let mut or0 = vdupq_n_u8(0);
        let mut or1 = vdupq_n_u8(0);
        let tail = line_width - 16;
        for i in 0..4 {
            let p = src.add(i * line_stride);
            let q0 = vld1q_u8(p);
            let q1 = vld1q_u8(p.add(16));
            let q2 = vld1q_u8(p.add(32));
            let q3 = vld1q_u8(p.add(if WIDE { 48 } else { tail }));
            let q4 = if WIDE { vld1q_u8(p.add(tail)) } else { q0 };
            if COPY {
                let d = dst.add(i * line_width);
                vst1q_u8(d, q0);
                vst1q_u8(d.add(16), q1);
                vst1q_u8(d.add(32), q2);
                vst1q_u8(d.add(if WIDE { 48 } else { tail }), q3);
                if WIDE {
                    vst1q_u8(d.add(tail), q4);
                }
            }
            let m0 = vorrq_u8(vceqq_u8(q0, LINE_FEED), vceqq_u8(q1, LINE_FEED));
            let m1 = vorrq_u8(vceqq_u8(q2, LINE_FEED), vceqq_u8(q3, LINE_FEED));
            or0 = vorrq_u8(or0, m0);
            or1 = vorrq_u8(or1, m1);
            if WIDE {
                or0 = vorrq_u8(or0, vceqq_u8(q4, LINE_FEED));
            }
        }
        vmaxvq_u8(vorrq_u8(or0, or1)) == 0
    }
}

#[inline(always)]
unsafe fn actg_mask(v: uint8x16_t) -> uint8x16_t {
    unsafe {
        vqtbl2q_u8(
            LUT_ACTG_XOR,
            veorq_u8(vandq_u8(v, UPPERCASE), vdupq_n_u8(0x40)),
        )
    }
}

#[inline(always)]
fn map_8x16x4<F>(v: uint8x16x4_t, mut f: F) -> uint8x16x4_t
where
    F: FnMut(uint8x16_t) -> uint8x16_t,
{
    uint8x16x4_t(f(v.0), f(v.1), f(v.2), f(v.3))
}

// computing movemask is significantly more expensive than on x86

/// Movemask for 4 de-interleaved 16-byte vector lanes (from `vld4q_u8`).
#[inline(always)]
fn movemask_64(v: uint8x16x4_t) -> u64 {
    // https://stackoverflow.com/questions/74722950/convert-vector-compare-mask-into-bit-mask-in-aarch64-simd-or-arm-neon/74748402#74748402
    unsafe {
        let mut a3 = v.3;
        core::arch::asm!(
            "sri {a3:v}.16b, {a2:v}.16b, #1",
            "sri {a1:v}.16b, {a0:v}.16b, #1",
            "sri {a3:v}.16b, {a1:v}.16b, #2",
            "sri {a3:v}.16b, {a3:v}.16b, #4",
            a3 = inout(vreg) a3,
            a2 = in(vreg) v.2,
            a1 = inout(vreg) v.1 => _,
            a0 = in(vreg) v.0,
            options(pure, nomem, nostack),
        );
        vget_lane_u64(
            vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(a3), 4)),
            0,
        )
    }
}

// Prevents LLVM from speculating `movemask_64` outside the `vminvq_u8 != 0xFF` branch.
// Takes 4 separate vectors so they stay in v0-v3 instead of spilling a 64B struct on the hot path.
#[cold]
#[inline(never)]
fn movemask_64_cold(v0: uint8x16_t, v1: uint8x16_t, v2: uint8x16_t, v3: uint8x16_t) -> u64 {
    movemask_64(uint8x16x4_t(v0, v1, v2, v3))
}

/// Movemask for 4 contiguous 16-byte vector lanes (from `vld1q_u8` / `ldp`).
#[inline(always)]
unsafe fn movemask_64_contiguous(
    eq0: uint8x16_t,
    eq1: uint8x16_t,
    eq2: uint8x16_t,
    eq3: uint8x16_t,
) -> u64 {
    unsafe {
        let lo = vsriq_n_u8::<1>(vuzp2q_u8(eq0, eq1), vuzp1q_u8(eq0, eq1));
        let hi = vsriq_n_u8::<1>(vuzp2q_u8(eq2, eq3), vuzp1q_u8(eq2, eq3));
        let packed = vsriq_n_u8::<2>(vuzp2q_u8(lo, hi), vuzp1q_u8(lo, hi));
        let lo_half = vget_low_u8(packed);
        let hi_half = vget_high_u8(packed);
        let final_packed = vsri_n_u8::<4>(vuzp2_u8(lo_half, hi_half), vuzp1_u8(lo_half, hi_half));
        vget_lane_u64::<0>(vreinterpret_u64_u8(final_packed))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const GREATER_THAN: uint8x16_t = unsafe { transmute([b'>'; 16]) };

    #[test]
    fn movemask_test() {
        unsafe {
            let buf = *b">CGT>CGT>CG>CG>CGTACGTACGT>CGT>CGT>CGT>CGT>CGT>CGTACGTACGT>CGT>A";
            let v = vld4q_u8(buf.as_ptr());
            let mask = map_8x16x4(v, |v| vceqq_u8(v, GREATER_THAN));
            let res = movemask_64(mask);
            assert_eq!(
                0b0100010000000000010001000100010001000100000000000100100100010001,
                res
            );
        }
    }

    #[test]
    fn movemask_contiguous_test() {
        unsafe {
            let buf = *b">CGT>CGT>CG>CG>CGTACGTACGT>CGT>CGT>CGT>CGT>CGT>CGTACGTACGT>CGT>A";
            let eq0 = vceqq_u8(vld1q_u8(buf.as_ptr()), GREATER_THAN);
            let eq1 = vceqq_u8(vld1q_u8(buf.as_ptr().add(16)), GREATER_THAN);
            let eq2 = vceqq_u8(vld1q_u8(buf.as_ptr().add(32)), GREATER_THAN);
            let eq3 = vceqq_u8(vld1q_u8(buf.as_ptr().add(48)), GREATER_THAN);
            let res = movemask_64_contiguous(eq0, eq1, eq2, eq3);
            assert_eq!(
                0b0100010000000000010001000100010001000100000000000100100100010001,
                res
            );
        }
    }
}
