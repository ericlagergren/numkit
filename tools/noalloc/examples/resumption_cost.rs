//! Host probe for pass resumption, uninterrupted evaluation and retained bytes.
#[path = "../src/counter.rs"]
mod counter;
#[path = "../src/resumption.rs"]
mod resumption;

use std::{
    hint::black_box,
    mem::size_of_val,
    sync::atomic::Ordering::Relaxed,
    time::{Duration, Instant},
};

use numkit::{
    Decimal, Rational, binary,
    real::{Real, RealEndpoint, RealError},
};
use resumption::{charged, one_unit, verify_shared_cache};

fn probe<T: RealEndpoint>(radix: &str, label: &str, expr: Real<T>) -> Result<(), RealError> {
    let expression_bytes = counter::LIVE.load(Relaxed);
    counter::PEAK.store(expression_bytes, Relaxed);
    let allocs_before = counter::calls();
    let mut reference = expr.evaluator();
    reference.step()?;
    let unrestricted_allocations = counter::calls() - allocs_before;
    let unrestricted_peak = counter::PEAK.load(Relaxed) - expression_bytes;
    let unrestricted_bytes = counter::LIVE.load(Relaxed) - expression_bytes;
    let progress = reference.progress();
    let allowance = charged(progress);
    let mut timings = [0.0; 7];
    for ns in &mut timings {
        let start = Instant::now();
        let mut calls = 0;
        while start.elapsed() < Duration::from_millis(100) {
            let mut evaluator = black_box(&expr).evaluator();
            evaluator.step()?;
            black_box(evaluator.bounds());
            calls += 1;
        }
        *ns = start.elapsed().as_nanos() as f64 / f64::from(calls);
    }
    timings.sort_by(f64::total_cmp);

    let initial = counter::LIVE.load(Relaxed);
    counter::PEAK.store(initial, Relaxed);
    let allocs_before = counter::calls();
    let mut sliced = expr.evaluator();
    let max_paused_bytes = one_unit(label, &reference, &mut sliced, initial)?;
    let sliced_peak = counter::PEAK.load(Relaxed) - initial;
    let stack_bytes = size_of_val(&sliced);
    let done_bytes = counter::LIVE.load(Relaxed) - initial;
    assert_eq!(done_bytes, unrestricted_bytes, "{label} retained cache");
    let sliced_progress = sliced.progress();
    let allocations = counter::calls() - allocs_before;
    drop(sliced);
    assert_eq!(counter::LIVE.load(Relaxed), initial);

    let mut dropped = expr.evaluator();
    assert!(!dropped.step_with_budget(allowance / 2)?);
    drop(dropped);
    assert_eq!(counter::LIVE.load(Relaxed), initial);
    drop(reference);
    assert_eq!(counter::LIVE.load(Relaxed), expression_bytes);

    println!(
        "{radix},{label},{allowance},true,{},{},{},{:.1},{stack_bytes},{max_paused_bytes},{done_bytes},{allocations},{unrestricted_peak},{unrestricted_bytes},{unrestricted_allocations},{sliced_peak}",
        sliced_progress.nodes_evaluated,
        sliced_progress.series_terms,
        sliced_progress.reductions,
        timings[timings.len() / 2],
    );
    Ok(())
}

fn verify_kernels<T: RealEndpoint>() -> Result<(), RealError> {
    let two = Real::<T>::from(2);
    let third = Real::from(Rational::new(1, 3)?);
    let probability = Real::from(Rational::new(1, 40)?);
    let offset = Real::pi() / &two + &third;
    let kernels = [
        ("pi", Real::pi()),
        ("exp", two.clone().exp()),
        ("ln", two.clone().ln()),
        ("exp_m1", third.clone().exp_m1()),
        ("ln_1p", third.clone().ln_1p()),
        ("sin", third.clone().sin()),
        ("cos", third.clone().cos()),
        ("tan", third.clone().tan()),
        ("sin offset", offset.clone().sin()),
        ("paired offset", offset.clone().sin() + offset.cos()),
        ("sinh", third.clone().sinh()),
        ("cosh", third.clone().cosh()),
        (
            "paired hyperbolic",
            third.clone().sinh() + third.clone().cosh(),
        ),
        ("tanh", third.clone().tanh()),
        ("atan", third.clone().atan()),
        ("asin", third.clone().asin()),
        ("acos", third.clone().acos()),
        ("atan2", third.clone().atan2(two.clone())),
        ("asinh", third.clone().asinh()),
        ("acosh", two.clone().acosh()),
        ("atanh", third.clone().atanh()),
        ("erf", third.clone().erf()),
        ("normal cdf", two.clone().normal_cdf()),
        ("normal sf", two.clone().normal_sf()),
        ("normal inverse", probability.normal_inv()),
        ("general power", two.clone().pow(third.clone().exp())),
        ("general logarithm", two.log(Real::from(7))),
    ];
    for (label, expr) in kernels {
        let initial = counter::LIVE.load(Relaxed);
        {
            let mut reference = expr.evaluator();
            reference.step()?;
            let mut sliced = expr.evaluator();
            one_unit(label, &reference, &mut sliced, initial)?;
        }
        assert_eq!(counter::LIVE.load(Relaxed), initial, "{label} drop");
    }
    Ok(())
}

fn run<T: RealEndpoint>(radix: &str) -> Result<(), RealError> {
    probe(
        radix,
        "arithmetic",
        Real::<T>::from(2).sqrt() - Real::from(1),
    )?;
    let x = Real::<T>::from(100);
    probe(radix, "paired", x.clone().sin() + x.cos())?;
    let x = Real::<T>::from(-7);
    probe(radix, "nested", x.erfc())?;
    probe(
        radix,
        "quantile",
        Real::<T>::from(Rational::new(1, 40)?).normal_isf(),
    )?;
    probe(
        radix,
        "power",
        Real::<T>::from(3).pow(Real::from(Rational::from_integer(-(1 << 100)))),
    )?;
    verify_kernels::<T>()?;
    verify_shared_cache::<T>()
}

fn main() -> Result<(), RealError> {
    println!(
        "radix,case,units,sliced_completed,sliced_nodes,sliced_terms,sliced_reductions,unrestricted_ns,evaluator_bytes,max_paused_heap_bytes,completed_heap_bytes,sliced_allocations,unrestricted_peak_heap_bytes,unrestricted_completed_heap_bytes,unrestricted_allocations,sliced_peak_heap_bytes"
    );
    run::<Decimal>("decimal")?;
    run::<binary::Float>("binary")
}
