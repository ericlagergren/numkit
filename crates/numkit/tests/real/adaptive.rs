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

    // Independent π leaves lie outside the algebraic zero test.
    let x = Real::pi() - Real::pi();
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

fn paired_costs<T: numkit::real::RealEndpoint + core::fmt::Debug>() {
    use numkit::real::Real as Expr;
    let p = Limits::new(16);
    let run = |expr: Expr<T>| {
        expr.evaluate_with_reductions(Accuracy::absolute(T::ONE), p, ReductionLimits::default())
    };
    for hyperbolic in [false, true] {
        let sine = |x: Expr<T>| if hyperbolic { x.sinh() } else { x.sin() };
        let cosine = |x: Expr<T>| if hyperbolic { x.cosh() } else { x.cos() };
        let x = Expr::from(2);
        let one = run(sine(x.clone()));
        for reverse in [false, true] {
            let difference = |a, b| {
                if reverse {
                    cosine(b) - sine(a)
                } else {
                    sine(a) - cosine(b)
                }
            };
            let shared = run(difference(x.clone(), x.clone()));
            let separate = run(difference(Expr::from(2), Expr::from(2)));
            assert_eq!(shared.evaluation.stop, Stop::Satisfied);
            assert_eq!(shared.evaluation.bounds, separate.evaluation.bounds);
            assert_eq!((shared.halvings, separate.halvings), (2, 4));
            let work = shared.evaluation.work;
            assert_eq!((work.nodes, work.scratch), (4, 4));
            assert_eq!(work.terms, one.evaluation.work.terms);
            assert_eq!(separate.evaluation.work.terms, 2 * work.terms);
        }
    }

    // Mixed families need both reductions. A right operand already in
    // the cache needs no additional node or scratch charge.
    let x = Expr::from(2);
    let mixed = run(x.clone().sin() + x.clone().cosh());
    assert_eq!(mixed.halvings, 4);
    let c = x.clone().cos();
    let cached = run(c.clone() + (x.sin() + c));
    assert_eq!((cached.evaluation.work.nodes, cached.halvings), (5, 4));

    // Distinct π nodes retain independent node and scratch charges.
    let pi = Expr::pi();
    let shared = run(pi.clone() + pi);
    let separate = run(Expr::pi() + Expr::pi());
    assert_eq!(shared.evaluation.bounds, separate.evaluation.bounds);
    let work = separate.evaluation.work;
    assert_eq!(work.terms, shared.evaluation.work.terms);
    assert_eq!((work.nodes, work.scratch), (3, 3));
}

#[test]
fn paired_series_and_pi_in_both_radices() {
    paired_costs::<Decimal>();
    paired_costs::<numkit::binary::Float>();
}

#[test]
fn paired_limits_and_retries() {
    let x = Real::from(2);
    let pair = x.clone().sin() + x.cos();
    let first = pair.evaluate(exact(), Limits::new(16));
    assert_eq!(first.stop, Stop::Precision);
    let terms = first.work.terms;
    let limits = Limits {
        max_terms: terms,
        max_nodes: 4,
        max_scratch: 4,
        ..Limits::new(16)
    };
    let policy = ReductionLimits {
        max_steps: 2,
        ..ReductionLimits::default()
    };
    let fits = pair.evaluate_with_reductions(exact(), limits, policy);
    assert_eq!(fits.evaluation, first);
    assert_eq!(fits.halvings, 2);
    for short in [
        Limits {
            max_nodes: 2,
            ..limits
        },
        Limits {
            max_scratch: 2,
            ..limits
        },
        Limits {
            max_terms: terms - 1,
            ..limits
        },
    ] {
        let stopped = pair.evaluate(exact(), short);
        assert_eq!(stopped.stop, Stop::Work);
        assert_eq!(stopped.bounds, None);
        assert_eq!(stopped.work.nodes, 2);
        assert_eq!(stopped.work.terms, short.max_terms);
        assert_eq!(
            stopped.work.scratch,
            if short.max_terms == terms { 2 } else { 1 }
        );
    }
    let steps = ReductionLimits {
        max_steps: 3,
        ..policy
    };
    let retry = pair.evaluate_with_reductions(exact(), Limits::new(32), steps);
    assert_eq!(retry.halvings, 3);
    assert_eq!(retry.evaluation.stop, Stop::Work);
    assert_eq!(retry.evaluation.bounds, first.bounds);

    let twice = Real::pi() + Real::pi();
    let initial = twice.evaluate(exact(), Limits::new(16));
    let capped = Limits {
        max_terms: initial.work.terms,
        ..Limits::new(32)
    };
    let retry = twice.evaluate(exact(), capped);
    assert_eq!(retry.stop, Stop::Work);
    assert_eq!(retry.bounds, initial.bounds);
    assert_eq!(retry.passes, 2);

    let invalid = Real::from(-1).sqrt();
    let failed = (invalid.clone().sinh() + invalid.cosh()).evaluate(exact(), limits);
    assert_eq!(failed.stop, Stop::Error(RealError::Domain));
    assert_eq!((failed.work.nodes, failed.work.terms), (2, 0));
}

#[test]
fn paired_zero_signs_and_denominator_domain() -> Result {
    for sign in [false, true] {
        let x = Real::try_from(if sign { -Decimal::ZERO } else { Decimal::ZERO })?;
        for (s, c) in [
            (x.clone().sin(), x.clone().cos()),
            (x.clone().sinh(), x.clone().cosh()),
        ] {
            let quotient = (s.clone() / c.clone()).evaluate(exact(), Limits::new(16));
            let (a, b) = quotient.result()?.into_bounds();
            for bound in [a, b] {
                assert!(bound.is_zero());
                assert_eq!(bound.is_sign_negative(), sign);
            }
            let inverse = (c / s).evaluate(exact(), Limits::new(16));
            assert_eq!(inverse.stop, Stop::Error(RealError::Domain));
        }
    }
    Ok(())
}
