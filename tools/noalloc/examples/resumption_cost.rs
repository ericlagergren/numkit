//! Host probe for pass resumption, uninterrupted evaluation and retained bytes.
#[path = "../src/counter.rs"]
mod counter;

use std::{
    hint::black_box,
    mem::size_of_val,
    sync::atomic::Ordering::Relaxed,
    time::{Duration, Instant},
};

use numkit::{
    Decimal, Rational, binary,
    real::{Progress, Real, RealEndpoint, RealError},
};

fn charged(p: Progress) -> usize {
    p.nodes_evaluated + p.reductions + p.series_terms
}

fn probe<T: RealEndpoint>(radix: &str, label: &str, expr: Real<T>) -> Result<(), RealError> {
    let mut reference = expr.evaluator();
    reference.step()?;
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
    let allocs_before = counter::calls();
    let mut sliced = expr.evaluator();
    let mut max_paused_bytes = 0;
    let mut finished = false;
    for _ in 0..allowance {
        finished = sliced.step_with_budget(1)?;
        if finished {
            break;
        }
        max_paused_bytes = max_paused_bytes.max(counter::LIVE.load(Relaxed) - initial);
    }
    if finished {
        assert!(sliced.bounds() == reference.bounds());
    }
    let stack_bytes = size_of_val(&sliced);
    let done_bytes = if finished {
        counter::LIVE.load(Relaxed) - initial
    } else {
        0
    };
    let sliced_progress = sliced.progress();
    let allocations = counter::calls() - allocs_before;
    drop(sliced);
    assert_eq!(counter::LIVE.load(Relaxed), initial);

    let mut dropped = expr.evaluator();
    assert!(!dropped.step_with_budget(allowance / 2)?);
    drop(dropped);
    assert_eq!(counter::LIVE.load(Relaxed), initial);

    println!(
        "{radix},{label},{allowance},{finished},{},{},{},{:.1},{stack_bytes},{max_paused_bytes},{done_bytes},{allocations}",
        sliced_progress.nodes_evaluated,
        sliced_progress.series_terms,
        sliced_progress.reductions,
        timings[timings.len() / 2],
    );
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
    )
}

fn main() -> Result<(), RealError> {
    println!(
        "radix,case,units,sliced_completed,sliced_nodes,sliced_terms,sliced_reductions,unrestricted_ns,evaluator_bytes,max_paused_heap_bytes,completed_heap_bytes,sliced_allocations"
    );
    run::<Decimal>("decimal")?;
    run::<binary::Float>("binary")
}
