//! Single-threaded adaptive evaluation across matched relative accuracy goals.
#[path = "../src/counter.rs"]
mod counter;

use std::{
    fmt::Debug,
    hint::black_box,
    sync::atomic::Ordering::Relaxed,
    time::{Duration, Instant},
};

use numkit::{
    ConversionError, Decimal, Rational,
    binary::Float,
    real::{Accuracy, Limits, Real, RealEndpoint, ReductionEvaluation, ReductionLimits, Stop},
};

type Result<T> = std::result::Result<T, ConversionError>;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Case {
    Subtract,
    Divide,
    Exp,
}

fn delta() -> Rational {
    Rational::new(1, 1 << 80).unwrap()
}

fn expression<T: RealEndpoint>(case: Case) -> Real<T> {
    if case == Case::Exp {
        return Real::e();
    }
    let gap = Real::from(delta());
    let root = (Real::from(1) + &gap).sqrt();
    match case {
        Case::Subtract => root - Real::from(1),
        Case::Divide => gap / (root + Real::from(1)),
        Case::Exp => unreachable!(),
    }
}

// The terms after 1/n! are bounded by the geometric tail with ratio 1/(n+1).
fn exp_bounds() -> Result<(Rational, Rational)> {
    let mut term = Rational::ONE;
    let mut sum = term.clone();
    for n in 1..=160 {
        term = term.checked_div(&Rational::from_integer(n))?;
        sum += &term;
    }
    let tail = term.checked_div(&Rational::from_integer(160))?;
    Ok((sum.clone(), sum + tail))
}

// Report the largest nonnegative k with width <= lo * 2^-k, or no such k.
fn check<T: RealEndpoint>(
    case: Case,
    report: &ReductionEvaluation<T>,
    exact: fn(&T) -> Result<Rational>,
    tolerance: &Rational,
) -> Result<Option<usize>> {
    let evaluation = &report.evaluation;
    let (lo, hi) = evaluation.bounds.as_ref().unwrap().as_bounds();
    let (lo, hi) = (exact(lo)?, exact(hi)?);
    assert!(lo >= Rational::ZERO && lo < hi);
    if case == Case::Exp {
        let (lower, upper) = exp_bounds()?;
        assert!(lo <= lower && upper <= hi);
        assert!(report.halvings > 0 && evaluation.work.terms > 0);
    } else {
        // y(y+2) is strictly increasing on the nonnegative axis.
        let polynomial = |y: &Rational| y * (y + Rational::from_integer(2));
        assert!(polynomial(&lo) <= delta() && delta() <= polynomial(&hi));
    }
    let width = &hi - &lo;
    assert_eq!(width <= &lo * tolerance, evaluation.stop == Stop::Satisfied);
    if width > lo {
        return Ok(None);
    }
    // The bit-length difference is either floor(log2(lo / width)) or
    // one more. Resolve the ambiguity with one exact comparison.
    fn bit_len(mut words: impl DoubleEndedIterator<Item = u64> + ExactSizeIterator) -> usize {
        let last = words.next_back().unwrap();
        64 * words.len() + (64 - last.leading_zeros()) as usize
    }
    let ratio = lo.checked_div(&width)?;
    let bits = bit_len(ratio.numerator_limbs()) - bit_len(ratio.denominator_limbs());
    let unit = Float::unit(-(bits as i64))?.to_rational()?;
    Ok(Some(bits - usize::from(ratio < unit)))
}

struct Cost {
    elapsed: Duration,
    calls: usize,
    peak: usize,
}

fn measure<T>(run: impl FnOnce() -> T) -> (T, Cost) {
    let live = counter::LIVE.load(Relaxed);
    counter::PEAK.store(live, Relaxed);
    let before = counter::calls();
    let start = Instant::now();
    let result = black_box(run());
    let elapsed = start.elapsed();
    let calls = counter::calls() - before;
    let peak = counter::PEAK.load(Relaxed) - live;
    (
        result,
        Cost {
            elapsed,
            calls,
            peak,
        },
    )
}

struct Probe<T: RealEndpoint> {
    case: Case,
    expr: Real<T>,
    goal: Accuracy<T>,
    limits: Limits,
    reference: ReductionEvaluation<T>,
    achieved: Option<usize>,
    setup: Cost,
    first: Cost,
}

impl<T: RealEndpoint + Debug> Probe<T> {
    fn new(
        case: Case,
        bits: usize,
        tight: bool,
        tolerance: &T,
        exact: fn(&T) -> Result<Rational>,
        precision: fn(usize) -> usize,
    ) -> Result<Self> {
        let ((expr, goal, limits), setup) = measure(|| {
            let expr = expression(case);
            let goal = Accuracy::relative(tolerance.clone());
            let mut limits = Limits::new(precision(bits + if tight { 32 } else { 112 }));
            limits.initial_precision = precision(16);
            (expr, goal, limits)
        });
        let request = goal.clone();
        let (reference, first) =
            measure(|| expr.evaluate_with_reductions(request, limits, ReductionLimits::default()));
        let expected = if tight && case == Case::Subtract {
            Stop::Precision
        } else {
            Stop::Satisfied
        };
        assert_eq!(
            reference.evaluation.stop, expected,
            "{case:?}, {bits} bits, {limits:?}"
        );
        let achieved = check(case, &reference, exact, &exact(tolerance)?)?;
        Ok(Self {
            case,
            expr,
            goal,
            limits,
            reference,
            achieved,
            setup,
            first,
        })
    }

    fn sample(&self, radix: &str, bits: usize, trial: usize) {
        let mut total = Duration::ZERO;
        let mut calls = 0;
        let mut counters = None;
        loop {
            let baseline = counter::LIVE.load(Relaxed);
            let goal = self.goal.clone();
            let (result, cost) = measure(|| {
                black_box(&self.expr).evaluate_with_reductions(
                    black_box(goal),
                    self.limits,
                    ReductionLimits::default(),
                )
            });
            total += cost.elapsed;
            calls += 1;
            let counts = (cost.calls, cost.peak);
            assert_eq!(*counters.get_or_insert(counts), counts);
            assert_eq!(result, self.reference);
            drop(result);
            assert_eq!(counter::LIVE.load(Relaxed), baseline);
            if total.as_millis() >= 20 {
                break;
            }
        }
        let (allocations, peak) = counters.unwrap();
        let ns = total.as_nanos() as f64 / calls as f64;
        let case = self.case;
        let cap = self.limits.max_precision;
        let r = &self.reference;
        let e = &r.evaluation;
        let work = e.work;
        let width = self
            .achieved
            .map_or_else(|| "-".to_owned(), |n| n.to_string());
        println!(
            "{radix},{bits},{case:?},{cap},{trial},{:?},{width},{},{},{},{},{},{},{},{},{allocations},{peak},{ns:.1},{},{},{},{},{},{}",
            e.stop,
            e.precision,
            e.passes,
            work.nodes,
            work.terms,
            work.scratch,
            work.subdivisions,
            r.halvings,
            r.square_roots,
            self.setup.calls,
            self.setup.peak,
            self.setup.elapsed.as_nanos(),
            self.first.calls,
            self.first.peak,
            self.first.elapsed.as_nanos(),
        );
    }
}

fn run<T: RealEndpoint + Debug>(
    radix: &str,
    bits: usize,
    tolerance: T,
    exact: fn(&T) -> Result<Rational>,
    precision: fn(usize) -> usize,
) -> Result<()> {
    assert_eq!(exact(&tolerance)?, Float::unit(bits as i64)?.to_rational()?);
    let mut probes = Vec::new();
    for (case, tight) in [
        (Case::Subtract, false),
        (Case::Divide, false),
        (Case::Subtract, true),
        (Case::Divide, true),
        (Case::Exp, false),
    ] {
        if case == Case::Exp && bits > 512 {
            continue;
        }
        probes.push(Probe::new(case, bits, tight, &tolerance, exact, precision)?);
    }
    for trial in 0..6 {
        for probe in &probes {
            probe.sample(radix, bits, trial);
        }
        probes.reverse();
    }
    Ok(())
}

fn main() -> Result<()> {
    println!(
        "radix,bits,case,cap,trial,stop,achieved_bits,precision,passes,nodes,terms,scratch,subdivisions,halvings,square_roots,allocations,peak_bytes,ns,setup_allocations,setup_peak_bytes,setup_ns,first_allocations,first_peak_bytes,first_ns"
    );
    // Include ceil(d * log2(10)) for d = 16, 34, 70, 100, 1000, 4096.
    for bits in [32, 54, 113, 233, 256, 333, 512, 3322, 13607] {
        let goal = Float::unit(bits as i64)?;
        run(
            "decimal",
            bits,
            goal.to_decimal_exact()?,
            Decimal::to_rational,
            |n| (n * 30103).div_ceil(100000),
        )?;
        run("binary", bits, goal, Float::to_rational, |n| n)?;
    }
    Ok(())
}
