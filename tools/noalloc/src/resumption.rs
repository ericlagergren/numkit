//! Shared verification for the Real allocation gate and resumption probe.

use core::sync::atomic::Ordering::Relaxed;

use numkit::{
    FloatContext, Rational,
    real::{Evaluator, Progress, Real, RealEndpoint, RealError},
};

use super::counter;

/// Work units independent of pass and cache hit counters.
pub(super) fn charged(p: Progress) -> usize {
    p.nodes_evaluated + p.reductions + p.series_terms
}

/// Compare a one-unit schedule with an unrestricted pass that already finished.
pub(super) fn one_unit<T: RealEndpoint>(
    label: &str,
    reference: &Evaluator<T>,
    sliced: &mut Evaluator<T>,
    initial: usize,
) -> Result<usize, RealError> {
    let start = charged(sliced.progress());
    let allowance = charged(reference.progress()) - start;
    let mut max_paused_bytes = 0;
    for unit in 0..allowance.max(1) {
        let finished = sliced.step_with_budget(usize::from(allowance > 0))?;
        assert_eq!(finished, unit + 1 >= allowance, "{label} completion");
        assert_eq!(
            charged(sliced.progress()),
            start + (unit + 1).min(allowance),
            "{label} progress in one unit"
        );
        if !finished {
            let live = counter::LIVE.load(Relaxed);
            max_paused_bytes = max_paused_bytes.max(live.saturating_sub(initial));
        }
    }
    assert!(sliced.bounds() == reference.bounds(), "{label} bounds");
    assert_eq!(
        sliced.progress(),
        reference.progress(),
        "{label} total work"
    );
    Ok(max_paused_bytes)
}

/// Reuse and recover completed nodes after the compact cache grows into a tree.
pub(super) fn verify_shared_cache<T: RealEndpoint>() -> Result<(), RealError> {
    let root = Real::<T>::from(2).sqrt();
    let third = Real::from(Rational::new(1, 3)?);
    let mut expr = &third + &root;
    for _ in 0..12 {
        expr = &expr + &root;
    }
    let initial = counter::LIVE.load(Relaxed);
    {
        let mut reference = expr.evaluator();
        let mut sliced = expr.evaluator();
        for _ in 0..2 {
            reference.step()?;
            one_unit("shared cache", &reference, &mut sliced, initial)?;
        }
        assert!(sliced.progress().cache_hits > 0);

        let mut cancelled = expr.evaluator();
        assert!(!cancelled.step_with_budget(12)?);
        let target = T::Context::new(32).map_err(|_| RealError::Limit)?;
        cancelled.refine_with(&target)?;
        let mut uniform = expr.evaluator();
        uniform.refine_with(&target)?;
        assert!(cancelled.bounds() == uniform.bounds());
    }
    assert_eq!(counter::LIVE.load(Relaxed), initial, "shared cache drop");
    Ok(())
}
