//! Reuse the BID64 inputs, batching and scheduling for other representations.
#![allow(clippy::unwrap_used, reason = "a failure here should stop the program")]

use std::hint::black_box;

use numkit::{
    Context, Decimal, DecimalDot, DecimalSum, Dpd64, ExactDot, ExactHigherMoments, ExactRegression,
    ExactSum, ExactVariance, Population, Rational, RationalDot, RationalSum, Status,
};
use numkit_rayon::{ParallelMoments, ParallelReduce};
use rayon::ThreadPool;

use super::{A, B, CHUNK, MODE, timings};

struct Case<'a> {
    pool: &'a ThreadPool,
    n: usize,
    check_only: bool,
}

impl Case<'_> {
    fn compare<T: Send + std::fmt::Debug>(
        &self,
        name: &str,
        serial: impl Fn() -> T,
        worker: impl Fn() -> T + Sync,
        same: impl Fn(&T, &T) -> bool,
    ) {
        let parallel = || self.pool.install(&worker);
        let a = serial();
        let b = parallel();
        assert!(
            same(&a, &b),
            "{name} n={} serial {a:?} parallel {b:?}",
            self.n
        );
        if !self.check_only {
            timings(name, self.n, serial, parallel);
        }
    }

    fn dpd(&self, x: &[Dpd64], y: &[Dpd64]) {
        let same =
            |a: &(Dpd64, Status), b: &(Dpd64, Status)| a.0.to_bits() == b.0.to_bits() && a.1 == b.1;
        self.compare(
            "dpd64_sum",
            || {
                let mut s = ExactSum::<Dpd64>::new();
                for &a in black_box(x) {
                    s.push(a).unwrap();
                }
                s.finish_round(MODE)
            },
            || {
                black_box(x)
                    .par_exact_sum(CHUNK)
                    .unwrap()
                    .finish_round(MODE)
            },
            same,
        );
        self.compare(
            "dpd64_dot",
            || {
                let mut s = ExactDot::<Dpd64>::new();
                for (&a, &b) in black_box(x).iter().zip(black_box(y)) {
                    s.add_product(a, b).unwrap();
                }
                s.finish_round(MODE)
            },
            || {
                black_box(x)
                    .par_exact_dot(black_box(y), CHUNK)
                    .unwrap()
                    .finish_round(MODE)
            },
            same,
        );
        self.compare(
            "dpd64_variance",
            || {
                let mut s = ExactVariance::<Dpd64>::new();
                for &a in black_box(x) {
                    s.push(a).unwrap();
                }
                s.variance_round(Population::Entire, MODE).unwrap()
            },
            || {
                black_box(x)
                    .par_exact_variance(CHUNK)
                    .unwrap()
                    .variance_round(Population::Entire, MODE)
                    .unwrap()
            },
            same,
        );
        self.compare(
            "dpd64_fourth",
            || {
                let mut s = ExactHigherMoments::<Dpd64>::new();
                for &a in black_box(x) {
                    s.push(a).unwrap();
                }
                s.fourth_round(MODE).unwrap()
            },
            || {
                black_box(x)
                    .par_exact_higher_moments(CHUNK)
                    .unwrap()
                    .fourth_round(MODE)
                    .unwrap()
            },
            same,
        );
        self.compare(
            "dpd64_slope",
            || {
                let mut s = ExactRegression::<Dpd64>::new();
                for (&a, &b) in black_box(x).iter().zip(black_box(y)) {
                    s.push(a, b).unwrap();
                }
                s.slope_round(MODE).unwrap()
            },
            || {
                black_box(x)
                    .par_exact_regression(black_box(y), CHUNK)
                    .unwrap()
                    .slope_round(MODE)
                    .unwrap()
            },
            same,
        );
    }

    fn decimal(&self, x: &[Decimal], y: &[Decimal]) {
        let cx = Context::new(16).unwrap().with_rounding(MODE);
        let same = |a: &(Decimal, Status), b: &(Decimal, Status)| {
            a.0.total_cmp(&b.0).is_eq() && a.1 == b.1
        };
        self.compare(
            "decimal_sum",
            || {
                let mut s = DecimalSum::new();
                for a in black_box(x) {
                    s.push(a).unwrap();
                }
                let mut context = cx;
                (s.finish_round(&mut context), context.status())
            },
            || {
                let s = black_box(x).par_exact_sum(CHUNK).unwrap();
                let mut context = cx;
                (s.finish_round(&mut context), context.status())
            },
            same,
        );
        self.compare(
            "decimal_dot",
            || {
                let mut s = DecimalDot::new();
                for (a, b) in black_box(x).iter().zip(black_box(y)) {
                    s.add_product(a, b).unwrap();
                }
                let mut context = cx;
                (s.finish_round(&mut context), context.status())
            },
            || {
                let s = black_box(x).par_exact_dot(black_box(y), CHUNK).unwrap();
                let mut context = cx;
                (s.finish_round(&mut context), context.status())
            },
            same,
        );
    }

    fn rational(&self, x: &[Rational], y: &[Rational]) {
        self.compare(
            "rational_sum",
            || {
                let mut s = RationalSum::default();
                for a in black_box(x) {
                    s.push(a).unwrap();
                }
                s.into_inner()
            },
            || black_box(x).par_exact_sum(CHUNK).unwrap().into_inner(),
            Rational::eq,
        );
        self.compare(
            "rational_dot",
            || {
                let mut s = RationalDot::default();
                for (a, b) in black_box(x).iter().zip(black_box(y)) {
                    s.add_product(a, b).unwrap();
                }
                s.into_inner()
            },
            || {
                black_box(x)
                    .par_exact_dot(black_box(y), CHUNK)
                    .unwrap()
                    .into_inner()
            },
            Rational::eq,
        );
    }
}

fn inputs<T: Clone>(pattern: [&str; 5], f: impl Fn(&str) -> T, n: usize) -> Vec<T> {
    pattern.map(f).into_iter().cycle().take(n).collect()
}

pub(super) fn run(pool: &ThreadPool, check_only: bool) {
    for n in [1024, 4096, 8192, 16_384, 65_536] {
        let case = Case {
            pool,
            n,
            check_only,
        };
        let dpd = |s: &str| Dpd64::parse_exact(s).unwrap();
        let decimal = |s: &str| s.parse::<Decimal>().unwrap();
        let rational = |s: &str| decimal(s).to_rational().unwrap();
        case.dpd(&inputs(A, dpd, n), &inputs(B, dpd, n));
        case.decimal(&inputs(A, decimal, n), &inputs(B, decimal, n));
        case.rational(&inputs(A, rational, n), &inputs(B, rational, n));
    }
    eprintln!("Verified all 45 parallel reductions against serial results");
}

#[test]
fn serial_equivalence() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    run(&pool, true);
}
