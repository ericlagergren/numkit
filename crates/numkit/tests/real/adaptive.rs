//! Stopping tests, resource accounting and compatibility with grid output.
use numkit::{
    Context, ConversionError, Decimal, Rational,
    real::{Accuracy, DecimalReal as Real, Limits, RealError, ReductionLimits, Stop},
};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

fn exact() -> Accuracy {
    Accuracy::absolute(Decimal::ZERO)
}

#[test]
fn directed_relative_threshold_on_both_sides() -> Result {
    // At three digits, |1/3| lies in [0.333, 0.334]. A threshold based
    // on 0.334, or rounded to nearest, could wrongly admit width 0.001.
    for sign in [1, -1] {
        let third = Real::from(Rational::new(sign, 3)?);
        let limits = Limits::new(3);
        let small = Accuracy::relative(Decimal::new(3002, 6));
        assert_eq!(third.evaluate(small, limits).stop, Stop::Precision);
        // Here both parts of the allowance are necessary. Rounding
        // 0.000666 + 0.0003339 up to 0.001 would wrongly pass.
        let relative = Decimal::new(2, 3);
        let below = Accuracy::mixed(Decimal::new(3339, 7), relative.clone());
        let equal = Accuracy::mixed(Decimal::new(334, 6), relative);
        assert_eq!(third.evaluate(below, limits).stop, Stop::Precision);
        assert_eq!(third.evaluate(equal, limits).stop, Stop::Satisfied);
        let large = Accuracy::relative(Decimal::new(301, 5));
        let b = third.evaluate(large, limits).result()?;
        let (lo, hi) = b.as_bounds();
        let three = Decimal::from(3);
        let target = Decimal::from(sign);
        assert!(lo * &three <= target && hi * &three >= target);
        assert_eq!(hi - lo, Decimal::new(1, 3));
    }
    Ok(())
}

#[test]
fn relative_near_zero_needs_an_absolute_fallback() -> Result {
    let limits = Limits::new(32);
    let relative = Decimal::new(1, 5);
    let zero = Real::from(0).evaluate(Accuracy::relative(relative.clone()), limits);
    assert_eq!(zero.passes, 1);
    assert!(zero.result()?.is_singleton());

    let x = Real::from(Rational::new(1, 3)?) * Real::from(3) - Real::from(1);
    assert!(x.evaluate(exact(), limits).result()?.is_singleton());
    // The algebraic proof does not cover a transcendental expression.
    let x = Real::pi().sin();
    let pure = x.evaluate(Accuracy::relative(relative.clone()), limits);
    assert_eq!(pure.stop, Stop::Precision);
    assert_eq!(pure.passes, 2);
    assert!(pure.bounds.as_ref().is_some_and(|b| b.contains_zero()));
    assert_eq!(pure.result(), Err(RealError::Unresolved));
    let mixed = x.evaluate(Accuracy::mixed(Decimal::new(1, 20), relative), limits);
    assert!(mixed.result()?.contains_zero());

    let quotient = (Real::from(1) / x).evaluate(exact(), limits);
    assert_eq!(quotient.stop, Stop::Precision);
    assert_eq!(quotient.bounds, None);
    assert_eq!(quotient.result(), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn large_scale_gap_and_cancellation() -> Result {
    for scale in [-200_000, 200_000] {
        let magnitude = Real::try_from(Decimal::new(1, scale))?;
        let x = magnitude * Real::from(2).sqrt();
        let report = x.evaluate(Accuracy::relative(Decimal::new(1, 12)), Limits::new(64));
        assert_eq!((report.precision, report.passes), (16, 1));
        let width = report.result()?.width_with(&mut Context::new(16)?)?;
        assert!(width <= Decimal::new(2, scale + 12));
    }
    let huge = Real::try_from(Decimal::new(1, -50))?;
    let gap = (huge.clone() + Real::from(1)) - huge;
    let early = gap.evaluate(exact(), Limits::new(45));
    assert_eq!((early.precision, early.passes), (45, 3));
    assert_eq!(early.stop, Stop::Precision);
    assert!(early.bounds.is_some_and(|b| b.contains(Decimal::ONE)));
    let complete = gap.evaluate(exact(), Limits::new(128));
    assert_eq!((complete.precision, complete.passes), (64, 3));
    let bounds = complete.result()?;
    assert!(bounds.is_singleton() && bounds.contains(Decimal::ONE));
    Ok(())
}

#[test]
fn shared_nodes_and_last_successful_pass() -> Result {
    let root = Real::from(2).sqrt();
    let twice = &root + &root;
    let goal = Accuracy::absolute(Decimal::new(1, 25));
    let mut limits = Limits::new(64);
    let complete = twice.evaluate(goal.clone(), limits);
    assert_eq!(complete.stop, Stop::Satisfied);
    assert_eq!((complete.precision, complete.passes), (32, 2));
    // The first pass visits 2, sqrt and +. The second can reuse only 2.
    assert_eq!(complete.work.nodes, 5);
    assert_eq!(complete.work.scratch, 4);
    assert_eq!((complete.work.terms, complete.work.subdivisions), (0, 0));
    let early = twice.evaluate(goal.clone(), Limits::new(16));
    assert_eq!(early.stop, Stop::Precision);
    let finer = complete.result()?;
    assert!(early.bounds.as_ref().is_some_and(|b| b.encloses(finer)));
    limits.max_nodes = 3;
    let exhausted = twice.evaluate(goal.clone(), limits);
    assert_eq!((exhausted.work.nodes, exhausted.passes), (3, 2));
    assert_eq!(exhausted.stop, Stop::Work);
    assert_eq!(exhausted.bounds, early.bounds);
    assert_eq!(exhausted.result(), Err(RealError::Limit));
    limits.max_nodes = 5;
    limits.max_scratch = 3;
    let short = twice.evaluate(goal, limits);
    assert_eq!(short.stop, Stop::Work);
    assert_eq!(short.work.scratch, 3);
    assert_eq!(short.bounds, early.bounds);
    Ok(())
}

#[test]
fn series_terms_are_charged_across_passes() {
    let goal = Accuracy::absolute(Decimal::new(1, 24));
    for x in [
        Real::pi(),
        Real::e(),
        Real::from(2).ln(),
        Real::from(1).sin(),
        Real::from(1).cos(),
    ] {
        let early = x.evaluate(goal.clone(), Limits::new(16));
        assert_eq!(early.stop, Stop::Precision);
        assert!(early.work.terms > 1);
        let mut limits = Limits::new(64);
        limits.max_terms = early.work.terms;
        let short = x.evaluate(goal.clone(), limits);
        assert_eq!(short.stop, Stop::Work);
        assert_eq!(short.work.terms, limits.max_terms);
        assert_eq!(short.bounds, early.bounds);
        limits.max_terms = 0;
        let empty = x.evaluate(goal.clone(), limits);
        assert_eq!(empty.stop, Stop::Work);
        assert_eq!(empty.work.terms, 0);
        assert_eq!(empty.bounds, None);
    }
}

#[test]
fn invalid_inputs_and_domains() {
    for invalid in [Decimal::from(-1), Decimal::NAN, Decimal::INFINITY] {
        let goal = Accuracy::mixed(Decimal::ONE, invalid);
        let report = Real::from(1).evaluate(goal, Limits::new(16));
        assert_eq!(
            report.stop,
            Stop::Error(RealError::Arithmetic(ConversionError::Invalid))
        );
        assert_eq!(report.passes, 0);
    }
    for limit in [0, Context::MAX_PRECISION + 1] {
        let report = Real::from(1).evaluate(exact(), Limits::new(limit));
        assert_eq!(report.stop, Stop::Error(RealError::Limit));
        assert_eq!((report.precision, report.work.nodes), (0, 0));
    }
    let report = Real::from(-1).sqrt().evaluate(exact(), Limits::new(64));
    assert_eq!(report.stop, Stop::Error(RealError::Domain));
    assert_eq!(report.passes, 1);
}

#[test]
fn only_enclose_formats_on_a_grid() -> Result {
    let root = Real::from(2).sqrt();
    let grid = root.enclose_with_limit(3, 19)?;
    let mut limits = Limits::new(19);
    limits.initial_precision = 19;
    let raw = root
        .evaluate(Accuracy::absolute(Decimal::new(1, 3)), limits)
        .result()?;
    assert_eq!(grid.to_string(), "[1.414, 1.415]");
    assert_ne!(raw, grid);
    assert!(grid.encloses(raw));
    Ok(())
}

#[test]
fn argument_reduction_budgets() -> Result {
    let x = Real::try_from(Decimal::from(2_147_483_649u64))?.cos();
    let goal = Accuracy::absolute(Decimal::new(1, 8));
    let run = |x: &Real, policy| {
        x.evaluate_with_reductions(goal.clone(), Limits::new(80), policy)
            .evaluation
            .result()
    };
    let mut policy = ReductionLimits::default();
    assert_eq!(run(&x, policy), Err(RealError::Limit));
    policy.max_halvings = 33;
    assert!(run(&x, policy)?.as_bounds().1 <= &Decimal::ONE);
    let log = Real::from(2).ln();
    policy.max_square_roots = 0;
    assert_eq!(run(&log, policy), Err(RealError::Limit));
    policy.max_square_roots = 1;
    assert!(run(&log, policy)?.as_bounds().0 > &Decimal::ZERO);
    Ok(())
}

#[test]
#[cfg(target_pointer_width = "64")]
fn wide_term_cap_respects_zero_work() {
    let mut limits = Limits::new(1 << 30);
    limits.initial_precision = limits.max_precision;
    limits.max_terms = 0;
    let tail = Real::from(12).normal_sf();
    assert_eq!(
        tail.evaluate(Accuracy::absolute(Decimal::ONE), limits).stop,
        Stop::Work
    );
}
