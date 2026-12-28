//! Alternate checked operations and compare against exact raw-word arithmetic.

use std::{fmt::Debug, hint::black_box, time::Instant};

use fixed::{
    FixedI64, FixedI128, FixedU64, FixedU128,
    types::extra::{U32, U96},
};
use num_bigint::{BigInt, Sign};
use numkit::{
    ConversionError::Range,
    Rounding::{Down, Floor},
    binary_fixed::{Q64, Q128, UQ64, UQ128},
};

use super::{counter, next};

const N: usize = 512;
const REPEATS: usize = 256;
const ROUNDS: usize = 12;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Work {
    Mul,
    Div,
    MixedMul,
}

// All inputs are exactly representable on the F=32 grid. The wider
// fractional representation gets the same value by a left shift.
fn inputs(work: Work, signed: bool) -> [(i128, i128); N] {
    let mut state = 0x3243_f6a8_885a_308d;
    let mut draw = |top: u32| -> i128 {
        let bit = 1_i128 << top;
        (i128::from(next(&mut state)) & (bit - 1)) | bit | 1
    };
    std::array::from_fn(|i| {
        let (a, b) = if work == Work::MixedMul && i % 4 < 2 {
            (draw(52), draw(51))
        } else {
            (draw(35), draw(31))
        };
        (if signed && i % 2 == 1 { -a } else { a }, b)
    })
}

#[derive(Debug, Default)]
struct Accuracy {
    exact: usize,
    overflow: usize,
    max_error: f64,
}

impl Accuracy {
    // Divide signed integers with truncation. Multiplication needs the
    // next lower integer for a negative product with a nonzero remainder.
    fn reference<W: TryFrom<BigInt>>(&mut self, work: Work, f: u32, a: i128, b: i128) -> Option<W> {
        let (n, d) = if work == Work::Div {
            (BigInt::from(a) << f, b)
        } else {
            (BigInt::from(a * b) << f, 1_i128 << 64)
        };
        let mut q = &n / d;
        if work != Work::Div && n.sign() == Sign::Minus && &n % d != BigInt::ZERO {
            q -= 1;
        }
        let residual = i128::try_from(&n - &q * d).unwrap().abs();
        assert!(residual < d);
        let out = W::try_from(q).ok();
        if out.is_none() {
            self.overflow += 1;
        } else if residual == 0 {
            self.exact += 1;
        } else {
            let error = residual as f64 / d as f64 / (1_u128 << f) as f64;
            self.max_error = self.max_error.max(error);
        }
        out
    }
}

fn fold(hash: u64, raw: Option<u128>) -> u64 {
    let entry = raw.map_or(0xd6e8_feb8_6659_fd93, |x| {
        (x as u64).wrapping_add(((x >> 64) as u64).rotate_left(17))
    });
    hash.rotate_left(13)
        .wrapping_mul(0x100_0000_01b3)
        .wrapping_add(entry)
}

#[inline(never)]
fn elapsed<W: Copy>(
    pairs: &[(W, W)],
    op: &impl Fn(W, W) -> Option<W>,
    bits: impl Fn(W) -> u128 + Copy,
    expected: u64,
) -> u128 {
    let before = counter::calls();
    let start = Instant::now();
    let mut hash = 0;
    for _ in 0..REPEATS {
        for pair in pairs {
            let (a, b) = black_box(*pair);
            hash = fold(hash, black_box(op(a, b)).map(bits));
        }
    }
    let ns = start.elapsed().as_nanos();
    assert_eq!(counter::calls(), before);
    assert_eq!(hash, expected);
    ns
}

struct Job {
    format: &'static str,
    accuracy: Accuracy,
    checksum: u64,
    run: Box<dyn Fn(bool) -> u128>,
    samples: [[u128; ROUNDS]; 2],
}

fn prepare<W>(
    format: &'static str,
    work: Work,
    f: u32,
    signed: bool,
    bits: impl Fn(W) -> u128 + Copy + 'static,
    kit: impl Fn(W, W) -> Option<W> + 'static,
    peer: impl Fn(W, W) -> Option<W> + 'static,
) -> Job
where
    W: Copy + Eq + Debug + TryFrom<BigInt> + TryFrom<i128> + 'static,
{
    let mut accuracy = Accuracy::default();
    let mut pairs = Vec::with_capacity(N);
    let mut values = Vec::with_capacity(N);
    for (a, b) in inputs(work, signed) {
        let raw = |x: i128| W::try_from(x << (f - 32)).ok().unwrap();
        let (x, y) = (raw(a), raw(b));
        let expected = accuracy.reference(work, f, a, b);
        assert_eq!(kit(x, y), expected);
        assert_eq!(peer(x, y), expected);
        pairs.push((x, y));
        values.push(expected.map(bits));
    }
    let mut checksum = 0;
    for _ in 0..REPEATS {
        checksum = values.iter().copied().fold(checksum, fold);
    }
    Job {
        format,
        accuracy,
        checksum,
        run: Box::new(move |ours| {
            if ours {
                elapsed(&pairs, &kit, bits, checksum)
            } else {
                elapsed(&pairs, &peer, bits, checksum)
            }
        }),
        samples: [[0; ROUNDS]; 2],
    }
}

macro_rules! job {
    ($work:expr, $q:ident, $fixed:ident, $word:ty, $frac:literal, $width:ty, $signed:literal) => {{
        type A = $q<$frac>;
        type B = $fixed<$width>;
        prepare(
            concat!(stringify!($q), ".", stringify!($frac)),
            $work,
            $frac,
            $signed,
            |x: $word| x as u128,
            move |a, b| {
                let (x, y) = (A::from_raw(a), A::from_raw(b));
                let r = if $work == Work::Div {
                    x.checked_div(y, Down)
                } else {
                    x.checked_mul(y, Floor)
                };
                match r {
                    Ok(q) => Some(q.raw()),
                    Err(Range) => None,
                    Err(e) => panic!("unexpected error {e}"),
                }
            },
            move |a, b| {
                let (x, y) = (B::from_bits(a), B::from_bits(b));
                if $work == Work::Div {
                    x.checked_div(y)
                } else {
                    x.checked_mul(y)
                }
                .map(B::to_bits)
            },
        )
    }};
}

fn jobs(work: Work) -> [Job; 6] {
    [
        job!(work, Q64, FixedI64, i64, 32, U32, true),
        job!(work, Q128, FixedI128, i128, 32, U32, true),
        job!(work, Q128, FixedI128, i128, 96, U96, true),
        job!(work, UQ64, FixedU64, u64, 32, U32, false),
        job!(work, UQ128, FixedU128, u128, 32, U32, false),
        job!(work, UQ128, FixedU128, u128, 96, U96, false),
    ]
}

pub(super) fn compare(process: usize) {
    if process == 1 {
        println!("process,work,format,library,ns,exact,overflow,max_error,checksum");
    }
    for work in [Work::Mul, Work::Div, Work::MixedMul] {
        let mut runs = jobs(work);
        for job in &runs {
            (job.run)(true);
            (job.run)(false);
        }
        for round in 0..ROUNDS {
            runs.rotate_left(1);
            for job in &mut runs {
                let first = (round + process) % 2;
                for library in [first, 1 - first] {
                    job.samples[library][round] = (job.run)(library == 0);
                }
            }
        }
        for job in runs {
            let Accuracy {
                exact,
                overflow,
                max_error,
            } = job.accuracy;
            for (name, mut samples) in ["numkit", "fixed"].into_iter().zip(job.samples) {
                samples.sort_unstable();
                let median = (samples[ROUNDS / 2] + samples[ROUNDS / 2 - 1]) as f64
                    / (2 * N * REPEATS) as f64;
                println!(
                    "{process},{work:?},{},{name},{median:.6},{exact},{overflow},{max_error:.8e},{:016x}",
                    job.format, job.checksum
                );
            }
        }
    }
}

#[test]
fn benchmark_inputs_match_both_libraries_and_exact_arithmetic() {
    for work in [Work::Mul, Work::Div, Work::MixedMul] {
        for (i, job) in jobs(work).into_iter().enumerate() {
            // F=32 on the wide word keeps all products. The other
            // two formats have only 32 integer bits (including any sign).
            let overflows = work == Work::MixedMul && i % 3 != 1;
            let a = job.accuracy;
            assert_eq!(a.overflow, if overflows { N / 2 } else { 0 });
            let f = if i % 3 == 2 { 96 } else { 32 };
            assert!(a.max_error < 2.0_f64.powi(-f));
            if work != Work::Div {
                // Odd input words make every F=32 product inexact.
                assert_eq!(a.exact, if f == 96 { N - a.overflow } else { 0 });
            }
        }
    }
}
