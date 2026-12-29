//! Resumable observation, sharing and mathematical decisions.
use core::cmp::Ordering;

use numkit::{
    Context, Decimal, Rational, Rounding, binary,
    real::{Accuracy, BinaryReal, DecimalReal as Real, RealError},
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
        assert!(Accuracy::relative(Decimal::new(1, 14)).satisfied(&b, &mut { cx })?);
        assert!(!Accuracy::absolute(Decimal::ZERO).satisfied(&b, &mut { cx })?);
        assert!(
            Accuracy::relative(-Decimal::ONE)
                .satisfied(&b, &mut { cx })
                .is_err()
        );
    }
    let near = (Real::pi() * Real::from(2)).sin().bounds_with(&cx)?;
    assert!(!Accuracy::relative(Decimal::ONE).satisfied(&near, &mut { cx })?);
    assert!(Accuracy::mixed(Decimal::new(1, 10), Decimal::ONE).satisfied(&near, &mut { cx })?);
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
