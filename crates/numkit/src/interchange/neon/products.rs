//! Test-only four-lane cent multiplication with ties to even.

use core::arch::aarch64::{
    int32x4_t, uint32x4_t, vabsq_s32, vaddq_u32, vandq_u32, vceqq_u32, vcgtq_u32, vcombine_s32,
    vcombine_u32, vcreate_s32, vdup_n_u32, vdupq_n_u32, veorq_s32, veorq_u32, vget_high_u32,
    vget_low_u32, vgetq_lane_s32, vmaxq_u32, vmaxvq_u32, vmovn_u64, vmull_u32, vmulq_u32,
    vorrq_u32, vreinterpretq_s32_u32, vreinterpretq_u32_s32, vshrq_n_s32, vshrq_n_u64, vsubq_u32,
};
use std::{hint::black_box, time::Instant};

use crate::{Bid32, ConversionError, Fixed32, Rounding::HalfEven, Status, batch::BatchError};

/// Integer coefficient in hundredths.
type Cents = Fixed32<2>;
/// A full vector of cents.
type Block = [Cents; 4];

/// The module requires little-endian AArch64. Only word alignment is needed.
#[target_feature(enable = "neon")]
fn lanes(block: &Block) -> int32x4_t {
    let [a, b, c, d] = block.map(|x| u64::from(x.raw() as u32));
    vcombine_s32(vcreate_s32(a | (b << 32)), vcreate_s32(c | (d << 32)))
}

/// For M = ceil(2^37 / 100), 100M = 2^37 + 28. For n < 2^32 the
/// excess in nM / 2^37 over n/100 is below 28/3200, less than 1/100.
/// Even remainder 99 cannot carry. The widened product fits in 63 bits.
#[target_feature(enable = "neon")]
fn round_cents(n: uint32x4_t) -> uint32x4_t {
    const M: u32 = 0x51eb_851f;
    const {
        assert!(100 * M as u64 == (1u64 << 37) + 28);
    }
    let m = vdup_n_u32(M);
    let lo = vmull_u32(vget_low_u32(n), m);
    let hi = vmull_u32(vget_high_u32(n), m);
    let q = vcombine_u32(
        vmovn_u64(vshrq_n_u64::<37>(lo)),
        vmovn_u64(vshrq_n_u64::<37>(hi)),
    );
    let r = vsubq_u32(n, vmulq_u32(q, vdupq_n_u32(100)));
    let half = vdupq_n_u32(50);
    let up = vorrq_u32(vcgtq_u32(r, half), vandq_u32(vceqq_u32(r, half), q));
    vaddq_u32(q, vandq_u32(up, vdupq_n_u32(1)))
}

/// A rejected vector has no side effects. Even MIN has its full unsigned
/// magnitude after the wrapping absolute value and unsigned reinterpretation.
#[target_feature(enable = "neon")]
fn kernel(a: &Block, b: &Block) -> Option<Block> {
    let (a, b) = (lanes(a), lanes(b));
    let x = vreinterpretq_u32_s32(vabsq_s32(a));
    let y = vreinterpretq_u32_s32(vabsq_s32(b));
    if vmaxvq_u32(vmaxq_u32(x, y)) > u32::from(u16::MAX) {
        return None;
    }
    // 65,535² fits in u32 and its rounded quotient fits in i32.
    let q = round_cents(vmulq_u32(x, y));
    let mask = vreinterpretq_u32_s32(vshrq_n_s32::<31>(veorq_s32(a, b)));
    let result = vreinterpretq_s32_u32(vsubq_u32(veorq_u32(q, mask), mask));
    Some(
        [
            vgetq_lane_s32::<0>(result),
            vgetq_lane_s32::<1>(result),
            vgetq_lane_s32::<2>(result),
            vgetq_lane_s32::<3>(result),
        ]
        .map(Cents::from_raw),
    )
}

/// Enter the guarded kernel only for complete blocks.
#[expect(unsafe_code, reason = "NEON target-feature call")]
fn block(a: &Block, b: &Block) -> Option<Block> {
    // SAFETY: the containing module requires NEON at compile time.
    unsafe { kernel(a, b) }
}

/// Commit only successful rows on fallback. Use absolute error indices.
fn scalar(a: &[Cents], b: &[Cents], out: &mut [Cents], base: usize) -> Result<(), BatchError> {
    for (i, ((&x, &y), slot)) in a.iter().zip(b).zip(out).enumerate() {
        *slot = x
            .checked_mul(y, HalfEven)
            .map_err(|error| BatchError::Row {
                index: base + i,
                error,
            })?;
    }
    Ok(())
}

/// Share slice validation and the scalar operation with the control.
fn product<const NEON: bool>(
    a: &[Cents],
    b: &[Cents],
    out: &mut [Cents],
) -> Result<(), BatchError> {
    if a.len() != b.len() || a.len() != out.len() {
        return Err(BatchError::Length);
    }
    if !NEON {
        return scalar(a, b, out, 0);
    }
    for (i, ((a, b), dst)) in a
        .chunks(4)
        .zip(b.chunks(4))
        .zip(out.chunks_mut(4))
        .enumerate()
    {
        if let (Ok(a), Ok(b)) = (a.try_into(), b.try_into())
            && let Some(z) = block(a, b)
        {
            dst.copy_from_slice(&z);
        } else {
            scalar(a, b, dst, 4 * i)?;
        }
    }
    Ok(())
}

/// Independent signed integer reference. The full product fits in i64.
fn expected(a: Cents, b: Cents) -> Result<Cents, ConversionError> {
    let n = i64::from(a.raw()) * i64::from(b.raw());
    let q = n / 100;
    let r = (n % 100).abs();
    let extra = i64::from(r > 50 || (r == 50 && q % 2 != 0));
    i32::try_from(q + n.signum() * extra)
        .map(Cents::from_raw)
        .map_err(|_| ConversionError::Range)
}

#[test]
fn all_small_magnitudes_and_ties() {
    for n in 0..=i32::from(u16::MAX) {
        let a = [n, -n, -n, n].map(Cents::from_raw);
        let b = [65_535, 65_535, 1, 1].map(Cents::from_raw);
        let want = a.iter().zip(b).map(|(&x, y)| expected(x, y).unwrap());
        assert!(block(&a, &b).unwrap().into_iter().eq(want));
    }
    for n in [i32::MIN, -65_536, 65_536, i32::MAX] {
        let wide = [Cents::ZERO, Cents::from_raw(n), Cents::ZERO, Cents::ZERO];
        assert_eq!(block(&wide, &[Cents::ZERO; 4]), None);
        assert_eq!(block(&[Cents::ZERO; 4], &wide), None);
    }
}

/// Aligned backing storage gives deterministic offsets modulo 16 bytes.
#[repr(align(16))]
struct Column([Cents; 80]);

#[test]
#[expect(
    clippy::indexing_slicing,
    reason = "offsets up to 3 plus at most 71 rows fit in each column"
)]
fn offsets_tails_and_first_overflow() {
    let sentinel = Cents::from_raw(-99);
    for off in 0..4 {
        let (rhs, dst) = ((off + 1) % 4, (off + 3) % 4);
        for n in (0..12).chain(63..72) {
            for first in 0..=n {
                let mut a = Column([Cents::ZERO; 80]);
                let mut b = Column([Cents::ZERO; 80]);
                let x = &mut a.0[off..off + n];
                let y = &mut b.0[rhs..rhs + n];
                let mut want = [sentinel; 80];
                for i in 0..n {
                    let (u, v) = if i == first {
                        (i32::MIN, -100)
                    } else if i == first + 1 {
                        (i32::MAX, 101)
                    } else {
                        match i % 12 {
                            4 => (i32::MIN, 100),
                            7 => (-65_536, 51),
                            _ => (i as i32 * 100 + 50, if i % 2 == 0 { -1 } else { 1 }),
                        }
                    };
                    x[i] = Cents::from_raw(u);
                    y[i] = Cents::from_raw(v);
                    if i < first {
                        want[dst + i] = expected(x[i], y[i]).unwrap();
                    }
                }
                let result = if first < n {
                    Err(BatchError::Row {
                        index: first,
                        error: ConversionError::Range,
                    })
                } else {
                    Ok(())
                };
                for op in [product::<false>, product::<true>, public] {
                    let mut output = Column([sentinel; 80]);
                    assert_eq!(op(x, y, &mut output.0[dst..dst + n]), result);
                    assert_eq!(output.0, want);
                }
            }
        }
    }
    let mut out = [sentinel; 4];
    assert_eq!(
        product::<true>(&[sentinel; 4], &[], &mut out),
        Err(BatchError::Length)
    );
    assert_eq!(out, [sentinel; 4]);
}

#[test]
fn bid32_words_flags_and_fixed_fallbacks() {
    let long = format!("-{}1.50", "0".repeat(1024));
    let fields = [
        "-0000000000000.00",
        "+0000000000001.50",
        "000000000000655.35",
        "00000000000100.00005",
        "99999.99",
        &long,
        "1.00e-0000000000",
        "-2",
        "0.50",
    ];
    let mut parsed = [(Bid32::ZERO, Status::EMPTY); 9];
    Bid32::batch_parse_round(&fields, &mut parsed, HalfEven).unwrap();
    for (i, (text, (value, flags))) in fields.iter().zip(parsed).enumerate() {
        let scanned = super::short(text);
        assert_eq!(scanned.is_some(), i < 4);
        let candidate = if let Some(z) = scanned {
            Bid32::scanned(z, HalfEven)
        } else {
            Bid32::parse_round(text, HalfEven).unwrap()
        };
        let (word, status) = Bid32::const_parse_round(text, HalfEven).unwrap();
        assert_eq!(
            (candidate.0.to_bits(), candidate.1),
            (word.to_bits(), status)
        );
        assert_eq!((value.to_bits(), flags), (word.to_bits(), status));
    }
    assert!(parsed[0].0.is_sign_negative());
    assert_eq!(parsed[3].1, Status::INEXACT | Status::ROUNDED);
    let words = parsed.map(|(v, _)| v);
    let mut a = [Cents::ZERO; 9];
    Bid32::batch_to_fixed_exact(&words, &mut a).unwrap();
    assert_eq!(
        a.map(Cents::raw),
        [0, 150, 65_535, 10_000, 9_999_999, -150, 100, -200, 50]
    );
    let b = [Cents::from_raw(-1); 9];
    for op in [product::<false>, product::<true>, public] {
        let mut out = [Cents::ZERO; 9];
        op(&a, &b, &mut out).unwrap();
        assert_eq!(
            out.map(Cents::raw),
            [0, -2, -655, -100, -100_000, 2, -1, 2, 0]
        );
    }
}

/// The public block implementation.
const fn public(a: &[Cents], b: &[Cents], out: &mut [Cents]) -> Result<(), BatchError> {
    Cents::batch_mul(a, b, out, HalfEven)
}

/// Identical inputs for scalar, shipping and NEON runs. An oversized
/// multiplier forces fallback without making the rounded result overflow.
fn inputs(n: usize, period: usize) -> (Vec<Cents>, Vec<Cents>) {
    (0..n)
        .map(|i| {
            let a = (i * 7919 % 65_536) as i32;
            let b = if period != 0 && i.is_multiple_of(period) {
                65_536
            } else {
                (i * 127 % 65_536) as i32
            };
            (
                Cents::from_raw(if i & 1 == 0 { a } else { -a }),
                Cents::from_raw(if i & 2 == 0 { b } else { -b }),
            )
        })
        .unzip()
}

/// Timing corpus label, length and fallback period (zero for none).
const CASES: [(&str, usize, usize); 5] = [
    ("tail", 3, 0),
    ("short", 7, 0),
    ("full", 1025, 0),
    ("mixed", 1025, 13),
    ("wide", 1025, 1),
];

/// One checked operation with an observable output buffer.
type Operation = fn(&[Cents], &[Cents], &mut [Cents]) -> Result<(), BatchError>;

/// Apply exactly the same stores and checks on all three paths.
fn run(op: Operation, a: &[Cents], b: &[Cents], out: &mut [Cents]) {
    assert_eq!(op(black_box(a), black_box(b), black_box(&mut *out)), Ok(()));
    black_box(out);
}

#[test]
fn benchmark_buffers() {
    for (_, n, period) in CASES {
        let (a, b) = inputs(n, period);
        let want: Vec<_> = a
            .iter()
            .zip(&b)
            .map(|(&x, &y)| expected(x, y).unwrap())
            .collect();
        for op in [product::<false>, public, product::<true>] {
            let mut out = vec![Cents::MIN; n];
            run(op, &a, &b, &mut out);
            assert_eq!(out, want);
        }
    }
}

/// Warm each path and check the final buffer outside the timer.
fn sample(op: Operation, a: &[Cents], b: &[Cents], want: &[Cents]) -> f64 {
    let mut out = vec![Cents::MIN; a.len()];
    run(op, a, b, &mut out);
    assert_eq!(out, want);
    let start = Instant::now();
    let mut rows = 0;
    loop {
        for _ in 0..64 {
            run(op, a, b, &mut out);
            rows += a.len();
        }
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 10 {
            assert_eq!(out, want);
            return elapsed.as_secs_f64() * 1e9 / rows as f64;
        }
    }
}

/// Alternate order across all six permutations.
#[test]
#[ignore = "native AArch64 only, run with --release --ignored --exact --nocapture"]
fn paired() {
    println!("corpus,sample,position,rows,path,ns_per_row");
    let scalar = ("scalar", product::<false> as Operation);
    let batch = ("batch", public as Operation);
    let neon = ("neon", product::<true> as Operation);
    let orders = [
        [scalar, batch, neon],
        [neon, batch, scalar],
        [batch, neon, scalar],
        [scalar, neon, batch],
        [neon, scalar, batch],
        [batch, scalar, neon],
    ];
    for (label, n, period) in CASES {
        let (a, b) = inputs(n, period);
        let want: Vec<_> = a
            .iter()
            .zip(&b)
            .map(|(&x, &y)| expected(x, y).unwrap())
            .collect();
        for (i, order) in orders.into_iter().cycle().take(12).enumerate() {
            for (j, (name, op)) in order.into_iter().enumerate() {
                let ns = sample(op, &a, &b, &want);
                println!("{label},{i},{j},{n},{name},{ns:.3}");
            }
        }
    }
}
