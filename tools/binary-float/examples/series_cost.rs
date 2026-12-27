//! Compare directed Horner evaluation of a finite Taylor polynomial.
//! Verify containment against an independent exact sum before timing.
#![forbid(unsafe_code)]

use std::{hint::black_box, time::Instant};

use binary_float_lab::{Binary, Context, Round};
use num_bigint::{BigInt, BigUint};
use numkit::{Context as DecimalContext, Conversion, Decimal, Rounding};
use rug::{Float, Integer, float::Round as MpRound};

// Inputs are signed multiples of 1/4, exactly representable at every width.
const QUARTERS: [i32; 4] = [1, 6, -6, -16];
const WIDTHS: [u32; 6] = [24, 53, 128, 256, 512, 1024];

struct Inputs<T> {
    x: [T; QUARTERS.len()],
    factors: Vec<T>,
}

impl<T: Clone> Inputs<T> {
    fn new(degree: u32, convert: impl Fn(i32) -> T) -> Self {
        Self {
            x: QUARTERS.map(&convert),
            factors: (1..=degree).map(|k| convert(4 * k as i32)).collect(),
        }
    }

    // Starting at 1, recurse y <- 1 + (x*y)/k from k=n down to k=1.
    // A negative x reverses order. Division by k preserves order.
    fn bounds(&self, i: usize, step: impl Fn(&T, &T, &T, &T, bool) -> T) -> (T, T) {
        let one = &self.factors[0];
        let mut lo = one.clone();
        let mut hi = one.clone();
        for k in self.factors.iter().rev() {
            if QUARTERS[i] < 0 {
                std::mem::swap(&mut lo, &mut hi);
            }
            lo = step(&self.x[i], &lo, k, one, false);
            hi = step(&self.x[i], &hi, k, one, true);
        }
        (lo, hi)
    }
}

fn lab(degree: u32, bits: u32) -> impl Fn(usize) -> (Binary, Binary) {
    let down = Context::new(bits, Round::Down).unwrap();
    let up = Context::new(bits, Round::Up).unwrap();
    let inputs = Inputs::new(degree, |q| down.from_parts(&q.into(), -2).unwrap().value);
    move |i| {
        inputs.bounds(i, |x, y, k, one, upper| {
            let cx = if upper { up } else { down };
            let product = cx.mul(x, y).unwrap().value;
            let ratio = cx.div(&product, k).unwrap().value;
            cx.add(one, &ratio).unwrap().value
        })
    }
}

fn mpfr(degree: u32, bits: u32) -> impl Fn(usize) -> (Float, Float) {
    let inputs = Inputs::new(degree, |q| Float::with_val(bits, q) >> 2);
    move |i| {
        inputs.bounds(i, |x, y, k, one, upper| {
            let mode = if upper { MpRound::Up } else { MpRound::Down };
            let product = Float::with_val_round(bits, x * y, mode).0;
            let ratio = Float::with_val_round(bits, &product / k, mode).0;
            Float::with_val_round(bits, one + &ratio, mode).0
        })
    }
}

fn decimal(degree: u32, digits: usize) -> impl Fn(usize) -> (Decimal, Decimal) {
    let cx = DecimalContext::new(digits).unwrap();
    let inputs = Inputs::new(degree, |q| {
        let Conversion::Exact(x) = Decimal::from_f64(f64::from(q) / 4.0) else {
            panic!("inexact input")
        };
        x
    });
    move |i| {
        inputs.bounds(i, |x, y, k, one, upper| {
            let mut ctx = cx.with_rounding(if upper {
                Rounding::Ceiling
            } else {
                Rounding::Floor
            });
            let product = ctx.mul(x, y);
            let ratio = ctx.div(&product, k);
            ctx.add(one, &ratio)
        })
    }
}

type Ratio = (BigInt, BigUint);

// Sum q^k * 4^(n-k) * (n!/k!) over the common denominator 4^n n!.
// This direct sum is independent of the rounded Horner recurrence.
fn exact(q: i32, n: u32) -> Ratio {
    let factorial = (1..=n).map(BigInt::from).product::<BigInt>();
    let mut coefficient = factorial.clone();
    let mut sum = BigInt::ZERO;
    for k in 0..=n {
        if k > 0 {
            coefficient /= k;
        }
        sum += (BigInt::from(q).pow(k) * &coefficient) << (2 * (n - k));
    }
    (sum, factorial.into_parts().1 << (2 * n))
}

fn mpfr_ratio(x: &Float) -> Ratio {
    let (n, e) = x.to_integer_exp().unwrap();
    (
        n.to_string().parse::<BigInt>().unwrap() << e.max(0) as u32,
        BigUint::from(1u8) << (-e).max(0) as u32,
    )
}

fn nearest(bits: u32, (n, d): &Ratio) -> Float {
    // Construct both integers exactly before a single MPFR division.
    let integer = |s: String| {
        let i: Integer = s.parse().unwrap();
        Float::with_val(i.significant_bits().max(2), i)
    };
    let a = integer(n.to_string());
    let b = integer(d.to_string());
    Float::with_val_round(bits, &a / &b, MpRound::Nearest).0
}

fn check<T>(
    cases: &[(Ratio, Float)],
    evaluate: &impl Fn(usize) -> (T, T),
    ratio: impl Fn(&T) -> Ratio,
) -> bool {
    let mut decided = true;
    for (i, ((n, d), target)) in cases.iter().enumerate() {
        let (lo, hi) = evaluate(i);
        let (lower, upper) = (ratio(&lo), ratio(&hi));
        let d = BigInt::from(d.clone());
        assert!(&lower.0 * &d <= n * BigInt::from(lower.1.clone()));
        assert!(&upper.0 * &d >= n * BigInt::from(upper.1.clone()));
        for end in [lower, upper] {
            decided &= nearest(target.prec(), &end) == *target;
        }
    }
    decided
}

// Optional Linux measurement for shared hosts. Reading the first field
// of schedstat gives the calling thread's scheduled runtime in nanoseconds.
fn thread_ns() -> u64 {
    std::fs::read_to_string("/proc/thread-self/schedstat")
        .expect("--cpu requires Linux scheduler statistics")
        .split_ascii_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

fn sample<T>(evaluate: &impl Fn(usize) -> T, cpu: bool) -> f64 {
    let cpu_start = cpu.then(thread_ns);
    let mut next = 15;
    let start = Instant::now();
    let mut count = 0usize;
    loop {
        for i in 0..QUARTERS.len() {
            black_box(evaluate(black_box(i)));
        }
        count += QUARTERS.len();
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= next {
            let Some(t) = cpu_start else {
                return elapsed.as_secs_f64() * 1.0e9 / count as f64;
            };
            let ns = thread_ns() - t;
            if ns >= 15_000_000 {
                return ns as f64 / count as f64;
            }
            assert!(elapsed.as_secs() < 10, "thread clock stalled");
            next = elapsed.as_millis() + 5;
        }
    }
}

fn measure(backends: [&dyn Fn() -> f64; 3]) -> [f64; 3] {
    let mut samples = [[0.0; 3]; 9];
    let mut order = [0, 1, 2];
    for row in &mut samples {
        for backend in order {
            row[backend] = backends[backend]();
        }
        order.rotate_left(1);
    }
    [0, 1, 2].map(|backend| {
        let mut times = samples.map(|row| row[backend]);
        times.sort_unstable_by(f64::total_cmp);
        times[4]
    })
}

fn compare(degree: u32, bits: u32, check_only: bool, cpu: bool) {
    let cases = QUARTERS.map(|q| {
        let ratio = exact(q, degree);
        let target = nearest(bits, &ratio);
        (ratio, target)
    });
    for guard in (0..=64).step_by(4) {
        let work = bits + guard;
        let digits = (work * 30103).div_ceil(100000) as usize;
        let binary = lab(degree, work);
        let rug = mpfr(degree, work);
        let dec = decimal(degree, digits);
        let decisions = [
            check(&cases, &binary, Binary::to_ratio),
            check(&cases, &rug, mpfr_ratio),
            check(&cases, &dec, |x| x.to_ratio().unwrap()),
        ];
        if decisions.into_iter().all(|v| v) {
            if !check_only {
                let [a, b, c] = measure([&|| sample(&binary, cpu), &|| sample(&rug, cpu), &|| {
                    sample(&dec, cpu)
                }]);
                println!("{degree},{bits},{work},{digits},{a:.1},{b:.1},{c:.1}");
            }
            return;
        }
    }
    panic!("unresolved degree {degree} at {bits} target bits");
}

fn run(check_only: bool, cpu: bool) {
    if !check_only {
        eprintln!(
            "Timing {} nanoseconds",
            if cpu { "thread CPU" } else { "wall" }
        );
        println!("degree,bits,work_bits,decimal_digits,lab_ns,rug_mpfr_ns,decimal_ns");
    }
    for degree in [32, 128] {
        for bits in WIDTHS {
            compare(degree, bits, check_only, cpu);
        }
    }
    eprintln!("Verified both endpoints against the exact sum and common MPFR target");
}

fn main() {
    run(
        std::env::args().any(|arg| arg == "--check"),
        std::env::args().any(|arg| arg == "--cpu"),
    );
}

#[test]
fn reversing_endpoints() {
    // 1 − 4 + 16/2 = 5. The nearest 24-bit neighbors of the degree
    // 32 sum at −4 require additional guard bits.
    let (num, den) = exact(-16, 2);
    assert_eq!(num, BigInt::from(den) * 5);
    let answer = exact(-16, 32);
    let target = nearest(24, &answer);
    let bound = lab(32, 24);
    assert!(!check(&[(answer, target)], &|_| bound(3), Binary::to_ratio));
}

#[test]
fn common_grid() {
    run(true, false);
}
