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
    ConversionError, Decimal, FloatContext, Rational,
    binary::Float,
    real::{Accuracy, Bounds, Progress, Real, RealEndpoint},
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

#[derive(Debug, PartialEq)]
struct Report<T> {
    bounds: Bounds<T>,
    progress: Progress,
    satisfied: bool,
}

#[derive(Clone, Copy, Debug)]
struct Schedule {
    initial: usize,
    cap: usize,
}

fn evaluate<T: RealEndpoint>(expr: &Real<T>, goal: &Accuracy<T>, schedule: Schedule) -> Report<T> {
    let mut evaluator = expr.evaluator();
    let mut precision = schedule.initial;
    loop {
        let mut cx = T::Context::new(precision).unwrap();
        evaluator.refine_with(&cx).unwrap();
        if let Some(bounds) = evaluator.bounds() {
            let satisfied = goal.satisfied(bounds, &mut cx).unwrap();
            if satisfied || precision == schedule.cap {
                return Report {
                    bounds: bounds.clone(),
                    progress: evaluator.progress(),
                    satisfied,
                };
            }
        }
        assert!(precision < schedule.cap);
        precision = (2 * precision).min(schedule.cap);
    }
}

// Report the largest nonnegative k with width <= lo * 2^-k, or no such k.
fn check<T: RealEndpoint>(
    case: Case,
    report: &Report<T>,
    exact: fn(&T) -> Result<Rational>,
    tolerance: &Rational,
) -> Result<Option<usize>> {
    let (lo, hi) = report.bounds.as_bounds();
    let (lo, hi) = (exact(lo)?, exact(hi)?);
    assert!(lo >= Rational::ZERO && lo < hi);
    if case == Case::Exp {
        let (lower, upper) = exp_bounds()?;
        assert!(lo <= lower && upper <= hi);
        assert!(report.progress.reductions > 0 && report.progress.series_terms > 0);
    } else {
        // y(y+2) is strictly increasing on the nonnegative axis.
        let polynomial = |y: &Rational| y * (y + Rational::from_integer(2));
        assert!(polynomial(&lo) <= delta() && delta() <= polynomial(&hi));
    }
    let width = &hi - &lo;
    assert_eq!(width <= &lo * tolerance, report.satisfied);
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
    schedule: Schedule,
    reference: Report<T>,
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
        let ((expr, goal, schedule), setup) = measure(|| {
            let expr = expression(case);
            let goal = Accuracy::relative(tolerance.clone());
            let schedule = Schedule {
                initial: precision(16),
                cap: precision(bits + if tight { 32 } else { 112 }),
            };
            (expr, goal, schedule)
        });
        let (reference, first) = measure(|| evaluate(&expr, &goal, schedule));
        assert!(reference.satisfied, "{case:?}, {bits} bits, {schedule:?}");
        let achieved = check(case, &reference, exact, &exact(tolerance)?)?;
        Ok(Self {
            case,
            expr,
            goal,
            schedule,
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
            let (result, cost) =
                measure(|| evaluate(black_box(&self.expr), black_box(&self.goal), self.schedule));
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
        let cap = self.schedule.cap;
        let r = &self.reference;
        let work = r.progress;
        let stop = if r.satisfied {
            "Satisfied"
        } else {
            "Precision"
        };
        let width = self
            .achieved
            .map_or_else(|| "-".to_owned(), |n| n.to_string());
        println!(
            "{radix},{bits},{case:?},{cap},{trial},{stop},{width},{},{},{},{},{},{},{allocations},{peak},{ns:.1},{},{},{},{},{},{}",
            work.precision,
            work.passes,
            work.nodes_evaluated,
            work.cache_hits,
            work.series_terms,
            work.reductions,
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

fn shared_expression() -> Real<Float> {
    let large = Real::from_exact(Float::unit(-132).unwrap()).unwrap();
    let third = Real::from(Rational::new(1, 3).unwrap());
    let exp = Real::e();
    ((&large + third) - large + &exp) + exp
}

fn shared_evaluate(expr: &Real<Float>, adaptive: bool) -> Report<Float> {
    let mut eval = expr.evaluator();
    let goal = Accuracy::absolute(Float::unit(8).unwrap());
    for uniform in [16, 32, 64, 128, 256, 512, 1024] {
        if adaptive {
            eval.step().unwrap();
        } else {
            eval.refine_with(&numkit::binary::Context::new(uniform).unwrap())
                .unwrap();
        }
        let mut cx = numkit::binary::Context::new(eval.progress().precision).unwrap();
        if let Some(bounds) = eval.bounds()
            && goal.satisfied(bounds, &mut cx).unwrap()
        {
            return Report {
                bounds: bounds.clone(),
                progress: eval.progress(),
                satisfied: true,
            };
        }
    }
    panic!("shared graph missed its target: {:?}", eval.progress());
}

fn shared_probe() -> Result<()> {
    let expr = shared_expression();
    let (lower, upper) = exp_bounds()?;
    let third = Rational::new(1, 3)?;
    let lower = &third + &lower + lower;
    let upper = &third + &upper + upper;
    println!("policy,trial,precision,passes,nodes,cache_hits,terms,reductions,peak_bytes,ns");
    for trial in 0..6 {
        for adaptive in [trial % 2 == 1, trial % 2 == 0] {
            let mut total = Duration::ZERO;
            let mut samples = 0;
            let (reference, first) = measure(|| shared_evaluate(&expr, adaptive));
            let (lo, hi) = reference.bounds.as_bounds();
            let (lo, hi) = (lo.to_rational()?, hi.to_rational()?);
            assert!(lo <= lower && upper <= hi);
            assert!(hi - lo <= Float::unit(8)?.to_rational()?);
            loop {
                let baseline = counter::LIVE.load(Relaxed);
                let (result, cost) = measure(|| shared_evaluate(black_box(&expr), adaptive));
                assert_eq!(result, reference);
                assert_eq!(cost.peak, first.peak);
                total += cost.elapsed;
                samples += 1;
                drop(result);
                assert_eq!(counter::LIVE.load(Relaxed), baseline);
                if total.as_millis() >= 20 {
                    break;
                }
            }
            let label = if adaptive { "adaptive" } else { "uniform" };
            let progress = reference.progress;
            let ns = total.as_nanos() as f64 / samples as f64;
            println!(
                "{label},{trial},{},{},{},{},{},{},{},{ns:.1}",
                progress.precision,
                progress.passes,
                progress.nodes_evaluated,
                progress.cache_hits,
                progress.series_terms,
                progress.reductions,
                first.peak,
            );
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    if std::env::args().nth(1).as_deref() == Some("--shared") {
        return shared_probe();
    }
    println!(
        "radix,bits,case,cap,trial,stop,achieved_bits,precision,passes,nodes,cache_hits,terms,reductions,allocations,peak_bytes,ns,setup_allocations,setup_peak_bytes,setup_ns,first_allocations,first_peak_bytes,first_ns"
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
