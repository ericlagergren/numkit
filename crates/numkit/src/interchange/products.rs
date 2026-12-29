//! Shared test-only rounded product comparisons and native timing.

#[cfg(target_arch = "aarch64")]
#[path = "neon/cent_kernel.rs"]
mod backend;
#[cfg(target_arch = "x86_64")]
#[path = "../simd/cent_kernel.rs"]
mod backend;

use std::{hint::black_box, time::Instant};

use backend::{LABEL, WIDTH, available, kernel};

use crate::{Bid32, ConversionError, Fixed32, Rounding::HalfEven, Status, batch::BatchError};

/// Integer coefficient in hundredths.
type Cents = Fixed32<2>;
/// A full vector of cents.
type Block = [Cents; WIDTH];

/// For M = ceil(2^37 / 100), 100M = 2^37 + 28. For n < 2^32 the
/// excess in nM / 2^37 over n/100 is below 28/3200, less than 1/100.
/// Even remainder 99 cannot carry. The widened product fits in 63 bits.
const RECIPROCAL: u32 = 0x51eb_851f;
const _: () = assert!(100 * RECIPROCAL as u64 == (1u64 << 37) + 28);

/// Enter the guarded kernel only for complete blocks.
#[expect(unsafe_code, reason = "guarded target-feature call")]
fn block(a: &Block, b: &Block) -> Option<Block> {
    if !available() {
        return None;
    }
    // SAFETY: the backend feature was checked above.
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
#[expect(unsafe_code, reason = "guarded target-feature call")]
fn product<const VECTOR: bool>(
    a: &[Cents],
    b: &[Cents],
    out: &mut [Cents],
) -> Result<(), BatchError> {
    if a.len() != b.len() || a.len() != out.len() {
        return Err(BatchError::Length);
    }
    if !VECTOR || !available() {
        return scalar(a, b, out, 0);
    }
    // SAFETY: the backend feature was checked above.
    unsafe { blocks(a, b, out) }
}

/// Enter the target-feature loop once per column. Keep partial vectors
/// and rejected groups in order on the scalar fallback.
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
fn blocks(a: &[Cents], b: &[Cents], out: &mut [Cents]) -> Result<(), BatchError> {
    for (i, ((a, b), dst)) in a
        .chunks(WIDTH)
        .zip(b.chunks(WIDTH))
        .zip(out.chunks_mut(WIDTH))
        .enumerate()
    {
        if let (Ok(a), Ok(b)) = (a.try_into(), b.try_into())
            && let Some(z) = kernel(a, b)
        {
            dst.copy_from_slice(&z);
        } else {
            scalar(a, b, dst, WIDTH * i)?;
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
    if !available() {
        return;
    }
    for start in (0..=i32::from(u16::MAX)).step_by(WIDTH / 4) {
        let a = core::array::from_fn(|i| {
            let n = start + (i / 4) as i32;
            Cents::from_raw(if matches!(i % 4, 1 | 2) { -n } else { n })
        });
        let b = core::array::from_fn(|i| Cents::from_raw(if i % 4 < 2 { 65_535 } else { 1 }));
        let want = a.iter().zip(b).map(|(&x, y)| expected(x, y).unwrap());
        assert!(block(&a, &b).unwrap().into_iter().eq(want));
    }
    for n in [i32::MIN, -65_536, 65_536, i32::MAX] {
        let mut wide = [Cents::ZERO; WIDTH];
        wide[WIDTH - 1] = Cents::from_raw(n);
        assert_eq!(block(&wide, &[Cents::ZERO; WIDTH]), None);
        assert_eq!(block(&[Cents::ZERO; WIDTH], &wide), None);
    }
}

/// Aligned backing storage gives deterministic offsets modulo the vector size.
#[repr(align(32))]
struct Column([Cents; 96]);

#[test]
#[expect(
    clippy::indexing_slicing,
    reason = "offsets up to 7 plus at most 79 rows fit in each column"
)]
fn offsets_tails_and_first_overflow() {
    let sentinel = Cents::from_raw(-99);
    for off in 0..WIDTH {
        let (rhs, dst) = ((off + 1) % WIDTH, (off + 3) % WIDTH);
        for n in (0..=16).chain(63..=79) {
            for first in 0..=n {
                let mut a = Column([Cents::ZERO; 96]);
                let mut b = Column([Cents::ZERO; 96]);
                let x = &mut a.0[off..off + n];
                let y = &mut b.0[rhs..rhs + n];
                let mut want = [sentinel; 96];
                for i in 0..n {
                    let (u, v) = if i == first {
                        (i32::MIN, -100)
                    } else if i == first + 1 {
                        (i32::MAX, 101)
                    } else {
                        match i % (3 * WIDTH) {
                            WIDTH => (i32::MIN, 100),
                            j if j == 2 * WIDTH - 1 => (-65_536, 51),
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
                    let mut output = Column([sentinel; 96]);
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
        #[cfg(target_arch = "aarch64")]
        let scanned = super::short(text);
        #[cfg(target_arch = "x86_64")]
        let scanned = crate::simd::short(text);
        // VBMI2 also accepts short fields. The long prefix always falls back.
        if cfg!(target_arch = "aarch64") || (available() && i < 4) || text.len() > 33 {
            assert_eq!(scanned.is_some(), i < 4);
        }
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

/// Identical inputs for scalar, public and vector runs. An oversized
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
const CASES: [(&str, usize, usize); 9] = [
    ("tail", 3, 0),
    ("short", 7, 0),
    ("eight", 8, 0),
    ("nine", 9, 0),
    ("fifteen", 15, 0),
    ("sixteen", 16, 0),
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
#[ignore = "native SIMD timing, run with --release --ignored --exact --nocapture"]
fn paired() {
    assert!(available(), "{LABEL} unavailable");
    println!("corpus,sample,position,rows,path,ns_per_row");
    let scalar = ("scalar", product::<false> as Operation);
    let batch = ("batch", public as Operation);
    let vector = (LABEL, product::<true> as Operation);
    let orders = [
        [scalar, batch, vector],
        [vector, batch, scalar],
        [batch, vector, scalar],
        [scalar, vector, batch],
        [vector, scalar, batch],
        [batch, scalar, vector],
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
