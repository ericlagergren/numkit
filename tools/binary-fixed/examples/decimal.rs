//! Decimal conversion accuracy, overflow and allocation-free timings.

use std::{fmt::Debug, hint::black_box, time::Instant};

use num_bigint::{BigInt, Sign};
use numkit::{
    ConversionError, Fixed64, Fixed128,
    Rounding::HalfEven,
    Status,
    binary_fixed::{Q64, Q128, UQ64, UQ128},
};

#[path = "../../noalloc/src/counter.rs"]
mod counter;

const N: usize = 512;
const REPEATS: usize = 64;
const ROUNDS: usize = 12;
const IN: i128 = 1_000_000_000;
const OUT: i128 = 10_000_000_000;
type Rounded<T> = Result<(T, Status), ConversionError>;

// Use the same input magnitudes at all widths. Apply alternating signs
// to the ordinary signed inputs, and mirror each signed boundary.
fn inputs(binary: bool, signed: bool) -> Vec<i128> {
    let mut words = vec![0];
    let mut add = |n: i128| {
        words.push(n);
        words.push(if signed { -n } else { n });
    };
    if binary {
        // At scale 10, odd multiples of 2^21 raw units on the F=32
        // input grid are exact ties. Straddle i64's output limits too.
        let limit = ((1_i128 << 63) << 32) / OUT;
        for center in [1 << 21, 3 << 21, limit] {
            for offset in -1..=1 {
                add(center + offset);
            }
        }
    } else {
        add(1);
        for bits in [31, 32, 95, 96] {
            for offset in -1..=1 {
                add((IN << bits) + offset);
            }
        }
    }
    let mut state = 0x3243_f6a8_885a_308d_u64;
    while words.len() < N {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let i = words.len();
        let raw = i128::from(state >> 2);
        let value = if i % 8 < 2 {
            if binary {
                raw | (1 << 62)
            } else {
                raw + (IN << 32)
            }
        } else if i % 8 < 4 {
            // Shared, exactly representable fractions in both directions.
            (raw % 4096) * if binary { 1 << 22 } else { IN / 512 }
        } else {
            raw >> 16
        };
        words.push(if signed && i % 2 == 1 { -value } else { value });
    }
    words
}

#[derive(Default)]
struct Accuracy {
    exact: usize,
    overflow: usize,
    max_error: f64,
}

impl Accuracy {
    // Compute the nearest integer to raw * to / from, breaking ties to even.
    // Check the destination word only after rounding the full numerator.
    fn check<W: TryFrom<BigInt>>(&mut self, raw: i128, from: i128, to: i128) -> Rounded<W> {
        let n = BigInt::from(raw) * to;
        let mut q = &n / from;
        let remainder = i128::try_from(&n % from).unwrap().abs();
        if 2 * remainder > from || (2 * remainder == from && q.bit(0)) {
            q += if n.sign() == Sign::Minus { -1 } else { 1 };
        }
        let error = i128::try_from(n - &q * from).unwrap().abs();
        assert!(2 * error <= from);
        let Ok(word) = W::try_from(q) else {
            self.overflow += 1;
            return Err(ConversionError::Range);
        };
        let status = if error == 0 {
            self.exact += 1;
            Status::EMPTY
        } else {
            self.max_error = self.max_error.max(error as f64 / from as f64 / to as f64);
            Status::INEXACT | Status::ROUNDED
        };
        Ok((word, status))
    }
}

struct Job {
    direction: &'static str,
    format: &'static str,
    accuracy: Accuracy,
    run: Box<dyn Fn() -> u128>,
    samples: [u128; ROUNDS],
}

fn prepare<I, W>(
    format: &'static str,
    signed: bool,
    f: u32,
    binary: bool,
    make: impl Fn(i128) -> I,
    convert: impl Fn(I) -> Rounded<W> + 'static,
) -> Job
where
    I: Copy + 'static,
    W: TryFrom<BigInt> + Debug + Eq,
{
    let mut accuracy = Accuracy::default();
    let (direction, from, to) = if binary {
        ("to_decimal", 1_i128 << 32, OUT)
    } else {
        ("from_decimal", IN, 1_i128 << f)
    };
    let mut data = Vec::with_capacity(N);
    for raw in inputs(binary, signed) {
        let expected = accuracy.check::<W>(raw, from, to);
        let input = make(raw);
        assert_eq!(convert(input), expected, "{direction} {format} raw {raw}");
        data.push(input);
    }

    let run = move || {
        let before = counter::calls();
        let start = Instant::now();
        for _ in 0..REPEATS {
            for &x in &data {
                let _ = black_box(convert(black_box(x)));
            }
        }
        let ns = start.elapsed().as_nanos();
        assert_eq!(counter::calls(), before);
        ns
    };
    Job {
        direction,
        format,
        accuracy,
        run: Box::new(run),
        samples: [0; ROUNDS],
    }
}

macro_rules! pair {
    ($q:ident, $word:ty, $f:literal, $signed:literal, $to:ident, $from:ident) => {{
        type Q = $q<$f>;
        let format = concat!(stringify!($q), ".", stringify!($f));
        [
            prepare(format, $signed, $f, false, Fixed128::<9>::from_raw, |x| {
                x.$to::<$f>(HalfEven).map(|(q, status)| (q.raw(), status))
            }),
            prepare(
                format,
                $signed,
                $f,
                true,
                |x| Q::from_raw(<$word>::try_from(x << ($f - 32)).unwrap()),
                |q| Fixed64::<10>::$from(q, HalfEven).map(|(x, status)| (x.raw(), status)),
            ),
        ]
    }};
}

fn jobs() -> Vec<Job> {
    [
        pair!(Q64, i64, 32, true, to_q64_round, from_q64_round),
        pair!(Q128, i128, 32, true, to_q128_round, from_q128_round),
        pair!(Q128, i128, 96, true, to_q128_round, from_q128_round),
        pair!(UQ64, u64, 32, false, to_uq64_round, from_uq64_round),
        pair!(UQ128, u128, 32, false, to_uq128_round, from_uq128_round),
        pair!(UQ128, u128, 96, false, to_uq128_round, from_uq128_round),
    ]
    .into_iter()
    .flatten()
    .collect()
}

fn main() {
    let process: usize = std::env::args().nth(1).map_or(1, |s| s.parse().unwrap());
    let mut runs = jobs();
    if process == 1 {
        println!("process,direction,format,ns,exact,rounded,overflow,max_error");
    }
    for job in &runs {
        (job.run)();
    }
    for round in 0..ROUNDS {
        runs.rotate_left(1);
        for job in &mut runs {
            job.samples[round] = (job.run)();
        }
    }
    for mut job in runs {
        job.samples.sort_unstable();
        let median = (job.samples[ROUNDS / 2] + job.samples[ROUNDS / 2 - 1]) as f64
            / (2 * N * REPEATS) as f64;
        let Accuracy {
            exact,
            overflow,
            max_error,
        } = job.accuracy;
        println!(
            "{process},{},{},{median:.6},{exact},{},{overflow},{max_error:.8e}",
            job.direction,
            job.format,
            N - exact - overflow
        );
    }
}

#[test]
fn check_batches() {
    // Keep the intended mix of successful, rounded and rejected inputs.
    for job in jobs() {
        let Accuracy {
            exact,
            overflow,
            max_error,
        } = job.accuracy;
        let counts = match (job.direction, job.format) {
            ("to_decimal", _) => (124, 124),
            (_, "Q64.32" | "Q128.96") => (123, 141),
            (_, "UQ64.32" | "UQ128.96") => (124, 136),
            (_, "Q128.32") => (127, 9),
            (_, "UQ128.32") => (128, 4),
            _ => panic!("unexpected format"),
        };
        assert_eq!((exact, overflow), counts);
        assert!(max_error > 0.0);
    }
}

// Scale nine cannot express a half-way point at either binary precision.
// Use a wider decimal to test both parities and a decimal unit on each side.
#[test]
fn decimal_midpoints() {
    use numkit::{Bid256, binary_fixed::FractionalBits128};

    fn check<const F: u8>()
    where
        (): FractionalBits128<F>,
    {
        for odd in [1_i32, 3] {
            let midpoint = BigInt::from(5).pow(u32::from(F) + 1) * odd * 10;
            for offset in -1_i32..=1 {
                let value =
                    Bid256::parse_exact(&format!("{}e-{}", &midpoint + offset, F + 2)).unwrap();
                let expected = if offset == 0 {
                    odd - 1
                } else if offset < 0 {
                    odd / 2
                } else {
                    odd / 2 + 1
                };
                for negative in [false, true] {
                    let input = if negative { -value } else { value };
                    let raw = i128::from(if negative { -expected } else { expected });
                    let status = Status::ROUNDED | Status::INEXACT;
                    assert_eq!(
                        input
                            .to_q128_round::<F>(HalfEven)
                            .map(|(v, s)| (v.raw(), s)),
                        Ok((raw, status))
                    );
                    assert_eq!(
                        input
                            .to_uq128_round::<F>(HalfEven)
                            .map(|(v, s)| (v.raw(), s)),
                        u128::try_from(raw)
                            .map(|r| (r, status))
                            .map_err(|_| ConversionError::Range)
                    );
                }
            }
        }
    }
    check::<32>();
    check::<96>();
}
