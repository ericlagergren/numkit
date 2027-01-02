//! Compare compact and full-precision radius updates at identical midpoints.
#![forbid(unsafe_code)]

use std::{hint::black_box, mem::size_of, time::Instant};

use binary_float_lab::{
    Binary, Context, Round,
    ball::{Ball, Mag},
};
use numkit::Rational;

#[path = "radius_cost/long.rs"]
mod long;

const LENGTH: usize = 256;
const WIDTHS: [u32; 8] = [53, 128, 256, 512, 1024, 2048, 4096, 8192];

fn exact(x: &Binary) -> Rational {
    let (n, d) = x.to_ratio();
    Rational::from_ratio(n, d).unwrap()
}

fn expand(cx: Context, radius: Mag) -> Binary {
    let r = cx
        .from_parts(&radius.significand().into(), radius.exponent())
        .unwrap();
    assert!(r.relation.is_eq());
    r.value
}

struct Step {
    center: Binary,
    rounding: Mag,
    full_rounding: Binary,
}

struct Chain {
    bits: u32,
    cx: Context,
    up: Context,
    factor: Ball,
    full_factor_radius: Binary,
    steps: Vec<Step>,
    result: Ball,
}

impl Chain {
    // Start at 1. Each positive factor has midpoint 2047/2048 and
    // radius 2^-40. Precompute midpoint products and local roundoff.
    fn new(bits: u32, length: usize) -> Self {
        let cx = Context::new(bits, Round::NearestEven).unwrap();
        let up = Context::new(bits, Round::Up).unwrap();
        let factor = Ball {
            midpoint: cx.from_parts(&2047.into(), -11).unwrap().value,
            radius: Mag::from_parts(1, -40).unwrap(),
        };
        let full_factor_radius = expand(up, factor.radius);
        let mut result = Ball::point(cx.from_parts(&1.into(), 0).unwrap().value);
        let mut steps = Vec::with_capacity(length);
        for _ in 0..length {
            let rounded = Ball::point(result.midpoint.clone())
                .mul(&Ball::point(factor.midpoint.clone()), cx)
                .unwrap();
            steps.push(Step {
                center: result.midpoint.clone(),
                rounding: rounded.radius,
                full_rounding: expand(up, rounded.radius),
            });
            result = result.mul(&factor, cx).unwrap();
            assert_eq!(result.midpoint, rounded.midpoint);
        }
        Self {
            bits,
            cx,
            up,
            factor,
            full_factor_radius,
            steps,
            result,
        }
    }

    fn compact(&self) -> Mag {
        let mut r = Mag::ZERO;
        for step in &self.steps {
            r = Mag::product_radius(&step.center, r, &self.factor.midpoint, self.factor.radius)
                .unwrap()
                .checked_add(step.rounding)
                .unwrap();
        }
        r
    }

    // All centers are positive. Keep the same arithmetic order as
    // Mag::product_radius, rounding every operation toward +infinity.
    fn full_step(&self, center: &Binary, r: &Binary, rounding: &Binary) -> Binary {
        let mul = |a: &Binary, b: &Binary| self.up.mul(a, b).unwrap().value;
        let add = |a: &Binary, b: &Binary| self.up.add(a, b).unwrap().value;
        let a = mul(center, &self.full_factor_radius);
        let b = mul(&self.factor.midpoint, r);
        let c = mul(r, &self.full_factor_radius);
        add(&add(&add(&a, &b), &c), rounding)
    }

    fn full(&self) -> Binary {
        let mut r = self.up.from_parts(&0.into(), 0).unwrap().value;
        for step in &self.steps {
            r = self.full_step(&step.center, &r, &step.full_rounding);
        }
        r
    }

    fn verify(&self) -> (usize, f64, f64) {
        let center = exact(&self.result.midpoint);
        let compact = self.compact();
        assert_eq!(compact, self.result.radius);
        let full = self.full();
        let bytes = size_of::<Binary>() + 8 * full.limbs().len();
        let small_radius = exact(&expand(self.up, compact));
        let full_radius = exact(&full);
        // For a positive factor the exact range is the interval
        // between the two endpoint powers.
        let power = |sign: i128| {
            Rational::new((2047 << 29) + sign, 1 << 40)
                .unwrap()
                .checked_powi(self.steps.len() as i32)
                .unwrap()
        };
        let (lo, hi) = (power(-1), power(1));
        for radius in [&small_radius, &full_radius] {
            assert!(&center - radius <= lo && hi <= &center + radius);
        }
        assert!(small_radius >= full_radius);
        let excess = (&small_radius - &full_radius)
            .checked_div(&full_radius)
            .unwrap();
        (
            bytes,
            2.0 * small_radius.to_f64().value(),
            excess.to_f64().value() * 1e6,
        )
    }
}

fn sample<T>(f: impl Fn(&Chain) -> T, chain: &Chain) -> f64 {
    let start = Instant::now();
    let mut count = 0u64;
    loop {
        black_box(f(black_box(chain)));
        count += chain.steps.len() as u64;
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 30 {
            return elapsed.as_secs_f64() * 1e9 / count as f64;
        }
    }
}

fn run(check_only: bool) {
    if !check_only {
        println!("bits,compact_bytes,full_bytes,compact_width,excess_ppm,compact_ns,full_ns");
    }
    for bits in WIDTHS {
        let chain = Chain::new(bits, LENGTH);
        let (bytes, width, excess) = chain.verify();
        if check_only {
            continue;
        }
        let mut pairs = [[0.0; 2]; 9];
        for (i, row) in pairs.iter_mut().enumerate() {
            for backend in [i % 2, 1 - i % 2] {
                row[backend] = if backend == 0 {
                    sample(Chain::compact, &chain)
                } else {
                    sample(Chain::full, &chain)
                };
            }
        }
        let [a, b] = [0, 1].map(|i| {
            let mut times = pairs.map(|pair| pair[i]);
            times.sort_unstable_by(f64::total_cmp);
            times[4]
        });
        println!(
            "{bits},{},{bytes},{width:.10e},{excess:.5},{a:.1},{b:.1}",
            size_of::<Mag>()
        );
    }
    eprintln!("Verified both enclosures against exact rational endpoint powers");
}

fn main() {
    let check = std::env::args().any(|arg| arg == "--check");
    if std::env::args().any(|arg| arg == "--long") {
        long::run(check);
    } else {
        run(check);
    }
}

#[test]
fn contains_exact_range() {
    run(true);
}
