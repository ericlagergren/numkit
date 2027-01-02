//! Resumable observation, sharing and mathematical decisions.
use core::cmp::Ordering;

use numkit::{
    Context, Decimal, Rational, Rounding, binary,
    real::{BinaryReal, DecimalReal as Real, RealError},
};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn resume_and_inspect_multiple_targets() -> Test {
    let x = Real::from(2).sqrt();
    let twice = &x + &x;
    let mut e = twice.evaluator();
    assert!(e.bounds().is_none());
    assert_eq!(e.try_sign()?, None);
    e.step()?;
    let first = e.progress();
    assert_eq!(
        (first.precision, first.passes, first.nodes_evaluated),
        (16, 1, 3)
    );
    assert!(first.cache_hits > 0);
    let coarse = e.bounds().ok_or("missing bounds")?.clone();
    assert_eq!(e.try_sign()?, Some(Ordering::Greater));
    let small = Context::new(8)?;
    let large = Context::new(34)?;
    assert_eq!(e.try_round_with(&small)?, Some(twice.round_with(&small)?));
    assert_eq!(e.try_round_with(&large)?, None);
    e.refine_with(&small)?;
    assert_eq!(e.progress(), first);
    e.step()?;
    assert_eq!(e.progress().nodes_evaluated, 5);
    e.step()?;
    assert!(coarse.encloses(e.bounds().ok_or("bounds")?.clone()));
    assert_eq!(e.try_round_with(&large)?, Some(twice.round_with(&large)?));
    assert_eq!(e.refine_with(&Context::UNLIMITED), Err(RealError::Limit));
    assert!(e.bounds().is_some());
    Ok(())
}

#[test]
fn uncertainty_and_errors() -> Test {
    let gap = Real::try_from("1.0000000000000000000000000001".parse::<Decimal>()?)? - Real::from(1);
    let mut e = (Real::from(1) / gap).evaluator();
    e.step()?;
    assert!(e.bounds().is_none());
    e.step()?;
    assert_eq!(e.try_sign()?, Some(Ordering::Greater));
    let mut bad = Real::from(-1).sqrt().evaluator();
    assert_eq!(bad.step(), Err(RealError::Domain));
    assert_eq!(bad.try_sign(), Err(RealError::Domain));
    assert!(bad.bounds().is_none());
    Ok(())
}

#[test]
fn absolute_relative_and_mixed_width() -> Test {
    let cx = Context::new(16)?;
    let x = Real::from(Rational::new(1, 3)?);
    for v in [x.clone(), -x] {
        let b = v.bounds_with(&cx)?;
        assert!(super::Goal::relative(Decimal::new(1, 14)).satisfied(&b, &mut { cx })?);
        assert!(!super::Goal::absolute(Decimal::ZERO).satisfied(&b, &mut { cx })?);
        assert!(
            super::Goal::relative(-Decimal::ONE)
                .satisfied(&b, &mut { cx })
                .is_err()
        );
    }
    let two = Real::from(1) + Real::from(1);
    let near = (Real::pi() * two).sin().bounds_with(&cx)?;
    assert!(!super::Goal::relative(Decimal::ONE).satisfied(&near, &mut { cx })?);
    assert!(super::Goal::mixed(Decimal::new(1, 10), Decimal::ONE).satisfied(&near, &mut { cx })?);
    Ok(())
}

#[test]
fn definedness_does_not_expand_the_value() -> Test {
    let huge = Real::from(2).powi(1_000_000_000);
    let mut e = (&huge - &huge).evaluator();
    e.step()?;
    assert_eq!(e.try_sign()?, Some(Ordering::Equal));
    assert_eq!(e.progress().nodes_evaluated, 1);
    let x = huge.exp();
    assert_eq!((&x / &x).round_with(&Context::DEFAULT)?, Decimal::ONE);
    let invalid = Real::from(-1).sqrt().exp();
    assert_eq!((&invalid / &invalid).sign(), Err(RealError::Domain));
    Ok(())
}

#[test]
fn algebraic_dependency_is_counted_once() -> Test {
    let mut x = Real::from(2).sqrt();
    for _ in 0..6 {
        x = &x + &x;
    }
    let y = Real::from(8192).sqrt();
    assert!((&x - &y).bounds_with(&Context::new(128)?)?.is_singleton());
    assert_eq!(x.compare(&y)?, Ordering::Equal);
    Ok(())
}

#[test]
fn power_and_log_domains() -> Test {
    let cx = Context::new(8)?.with_rounding(Rounding::Floor);
    for (x, expected) in [
        (Real::from(-2).powi(3), Decimal::from(-8)),
        (Real::from(-8).nth_root(3), Decimal::from(-2)),
        (Real::from(-8).pow_ratio(4, 6), Decimal::from(4)),
        (Real::from(-8).pow_ratio(-1, 3), Decimal::new(-5, 1)),
        (
            Real::from(9).pow(Real::from(1) / Real::from(2)),
            Decimal::from(3),
        ),
        (
            Real::from(9).pow(Real::from(Rational::new(1, 2)?)),
            Decimal::from(3),
        ),
        (
            Real::from(9).pow(Real::try_from(Decimal::new(5, 1))?),
            Decimal::from(3),
        ),
        (Real::from(2).log(Real::from(4)), Decimal::new(5, 1)),
    ] {
        assert_eq!(x.round_with(&cx)?, expected);
    }
    for x in [
        Real::from(0).powi(0),
        Real::from(0).powi(-1),
        Real::from(-2).nth_root(4),
        Real::from(-2).pow(Real::from(3)),
        Real::from(3).nth_root(0),
        Real::from(2).pow_ratio(1, 0),
    ] {
        assert_eq!(x.sign(), Err(RealError::Domain));
    }
    let root = BinaryReal::from(-8).nth_root(3);
    assert_eq!(
        root.round_with(&binary::Context::BINARY64)?,
        binary::Float::from(-2)
    );
    Ok(())
}

#[test]
fn symbolic_powers_and_conditional_identities() -> Test {
    let cx = Context::new(7)?.with_rounding(Rounding::Floor);
    let x = Real::from(2).ln();
    assert_eq!((&x / &x).round_with(&cx)?, Decimal::ONE);
    assert_eq!(x.clone().log(x).round_with(&cx)?, Decimal::ONE);
    assert_eq!(Real::from(1).exp().ln().round_with(&cx)?, Decimal::ONE);
    let z = Real::from(1).ln();
    assert_eq!((&z / &z).sign(), Err(RealError::Domain));
    assert_eq!(
        Real::from(1).log(Real::from(1)).sign(),
        Err(RealError::Domain)
    );
    assert_eq!(
        Real::from(-1).sqrt().exp().ln().sign(),
        Err(RealError::Domain)
    );
    let large = Real::try_from(Decimal::new(1, -5000))?;
    assert_eq!(
        large.log(Real::from(10)).round_with(&cx)?,
        Decimal::from(5000)
    );
    let a = Real::from(Rational::new(49, 121)?);
    let b = Real::from(Rational::new(11, 7)?);
    assert_eq!(a.log(b).round_with(&cx)?, Decimal::from(-2));
    Ok(())
}

fn paired_costs<T: numkit::real::RealEndpoint + core::fmt::Debug>() -> Test {
    use numkit::real::Real as Expr;
    let run = |expr: Expr<T>| -> Result<_, RealError> {
        let mut eval = expr.evaluator();
        eval.step()?;
        Ok((eval.bounds().cloned(), eval.progress()))
    };
    for hyperbolic in [false, true] {
        let sine = |x: Expr<T>| if hyperbolic { x.sinh() } else { x.sin() };
        let cosine = |x: Expr<T>| if hyperbolic { x.cosh() } else { x.cos() };
        let x = Expr::from(2);
        let (_, one) = run(sine(x.clone()))?;
        for reverse in [false, true] {
            let difference = |a, b| {
                if reverse {
                    cosine(b) - sine(a)
                } else {
                    sine(a) - cosine(b)
                }
            };
            let (shared_bounds, shared) = run(difference(x.clone(), x.clone()))?;
            let (separate_bounds, separate) = run(difference(Expr::from(2), Expr::from(2)))?;
            assert!(shared_bounds.is_some());
            assert_eq!(shared_bounds, separate_bounds);
            assert_eq!((shared.reductions, separate.reductions), (2, 4));
            assert_eq!(shared.nodes_evaluated, 4);
            assert_eq!(shared.series_terms, one.series_terms);
            assert_eq!(separate.series_terms, 2 * one.series_terms);
        }
    }

    // Mixed families need both reductions. A cached right operand
    // needs no additional node charge.
    let x = Expr::from(2);
    let (_, mixed) = run(x.clone().sin() + x.clone().cosh())?;
    assert_eq!(mixed.reductions, 4);
    let c = x.clone().cos();
    let (_, cached) = run(c.clone() + (x.sin() + c))?;
    assert_eq!((cached.nodes_evaluated, cached.reductions), (5, 4));

    let pi = Expr::pi();
    let (shared_bounds, shared) = run(pi.clone() + pi)?;
    let (separate_bounds, separate) = run(Expr::pi() + Expr::pi())?;
    assert_eq!(shared_bounds, separate_bounds);
    assert_eq!(shared.series_terms, separate.series_terms);
    assert_eq!(separate.nodes_evaluated, 3);
    Ok(())
}

#[test]
fn paired_series_and_pi_in_both_radices() -> Test {
    paired_costs::<Decimal>()?;
    paired_costs::<binary::Float>()
}

#[test]
fn paired_limits_and_retries() -> Test {
    let x = Real::from(2);
    let pair = x.clone().sin() + x.cos();
    let mut first = pair.evaluator();
    first.step()?;
    let cost = first.progress();
    let through_series = 2 + cost.reductions + cost.series_terms;

    let mut partial = pair.evaluator();
    assert!(!partial.step_with_budget(through_series - 1)?);
    assert_eq!(partial.bounds(), None);
    assert_eq!(partial.progress().nodes_evaluated, 2);
    assert_eq!(partial.progress().series_terms, cost.series_terms - 1);
    partial.step()?;
    assert_eq!(partial.bounds(), first.bounds());
    assert_eq!(partial.progress().passes, 1);

    let mut stopped = pair.evaluator();
    assert!(!stopped.step_with_budget(through_series)?);
    assert_eq!(stopped.bounds(), None);
    assert_eq!(stopped.progress().nodes_evaluated, 2);
    assert_eq!(stopped.progress().series_terms, cost.series_terms);
    assert!(stopped.step_with_budget(2)?);
    assert_eq!(stopped.bounds(), first.bounds());
    assert_eq!(stopped.progress().nodes_evaluated, cost.nodes_evaluated);
    assert_eq!(stopped.progress().series_terms, cost.series_terms);
    assert_eq!(stopped.progress().passes, 1);
    let initial = stopped.bounds().cloned();
    assert!(!stopped.step_with_budget(2)?);
    assert_eq!(stopped.bounds().cloned(), initial);
    assert_eq!(stopped.progress().passes, 2);
    stopped.step()?;
    assert_eq!(stopped.progress().passes, 2);
    first.step()?;
    assert_eq!(stopped.bounds(), first.bounds());

    let pi = Real::pi();
    let mut shared = (pi.clone() + pi).evaluator();
    shared.step()?;
    let mut distinct = (Real::pi() + Real::pi()).evaluator();
    assert!(!distinct.step_with_budget(1 + shared.progress().series_terms)?);
    assert_eq!(distinct.progress().nodes_evaluated, 1);
    assert!(distinct.step_with_budget(2)?);
    assert_eq!(distinct.bounds(), shared.bounds());
    assert_eq!(
        distinct.progress().series_terms,
        shared.progress().series_terms
    );
    distinct.step()?;
    shared.step()?;
    assert_eq!(distinct.bounds(), shared.bounds());
    assert_eq!(
        distinct.progress().series_terms,
        shared.progress().series_terms
    );

    let invalid = Real::from(-1).sqrt();
    let mut failed = (invalid.clone().sinh() + invalid.cosh()).evaluator();
    assert_eq!(failed.step(), Err(RealError::Domain));
    let work = failed.progress();
    assert_eq!((work.nodes_evaluated, work.series_terms), (2, 0));
    Ok(())
}

#[test]
fn paired_zeros_and_denominator_domain() -> Test {
    for zero in [-Decimal::ZERO, Decimal::ZERO] {
        let x = Real::try_from(zero)?;
        for (s, c) in [
            (x.clone().sin(), x.clone().cos()),
            (x.clone().sinh(), x.clone().cosh()),
        ] {
            let (a, b) = (&s / &c).enclose(16)?.into_bounds();
            for bound in [a, b] {
                assert!(bound.is_zero());
                assert!(!bound.is_sign_negative());
            }
            assert_eq!((c / s).evaluator().step(), Err(RealError::Domain));
        }
    }
    Ok(())
}
