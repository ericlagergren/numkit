//! Prove a zero operand before a domain check, preserving signs and costs.
use core::cmp::Ordering::{Equal, Greater};

use numkit::{
    Decimal, FloatContext, Rational,
    binary::Float,
    real::{Limits, Real, RealEndpoint, RealError, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn proven_boundary_and_nearby_nonzeros() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let gap = r(2).sqrt() * r(2).sqrt() - r(2);
        let cx = T::Context::new(64)?;
        for degree in [2, 3, 4] {
            let root = gap.clone().nth_root(degree);
            assert_eq!(root.sign(64)?.value, Equal);
            let (lo, hi) = root.bounds_with(&cx)?.into_bounds();
            assert!(lo.is_zero() && lo.is_sign_negative());
            assert!(hi.is_zero() && !hi.is_sign_negative());
            assert_eq!(root.round_with(&cx, 64), Err(RealError::Unresolved));
        }
        for invalid in [
            r(1) / &gap,
            gap.clone().ln(),
            gap.clone().ln().exp(),
            (r(-1).sqrt() - &gap).sqrt(),
        ] {
            assert_eq!(invalid.bounds_with(&cx), Err(RealError::Domain));
        }
        let epsilon = Real::<T>::from(Rational::new(1, 10_u128.pow(24))?);
        let above = &gap + &epsilon;
        let below = &gap - epsilon;
        for x in [above.clone(), below.clone()] {
            assert_eq!(x.sqrt().sign(8), Err(RealError::Unresolved));
        }
        assert_eq!(above.clone().sqrt().sign(128)?.value, Greater);
        assert_eq!((r(1) / above).sign(128)?.value, Greater);
        assert_eq!(below.sqrt().sign(128), Err(RealError::Domain));
        let unsupported = Real::<T>::pi() - Real::pi();
        assert_eq!(unsupported.sqrt().sign(32), Err(RealError::Unresolved));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn shared_operands_preserve_zero_signs_in_both_orders() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let gap = r(2).sqrt() - r(2).sqrt();
        let root = gap.clone().sqrt();
        let angle = gap.clone().atan2(r(-1));
        for x in [&root + &angle, &angle + &root] {
            assert_eq!(x.sign(64), Err(RealError::Unresolved));
        }
        let invalid = r(1) / &gap;
        for x in [&root + &invalid, &invalid + &root] {
            assert_eq!(x.sign(64), Err(RealError::Domain));
        }
        let cx = T::Context::new(16)?;
        for negative in [true, false] {
            let zero = Real::<T>::from_exact(if negative { -T::ZERO } else { T::ZERO })?;
            let root = zero.clone().sqrt();
            let x = &root + &zero;
            let value = x.round_with(&cx, 32)?.value;
            assert!(value.is_zero());
            assert_eq!(value.is_sign_negative(), negative);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn charge_nodes_before_proving_the_boundary() -> Test {
    let mut gap = Real::<Decimal>::from(2).sqrt() - Real::from(2).sqrt();
    for _ in 0..1024 {
        gap = -gap;
    }
    let root = gap.clone().sqrt();
    // Five nodes for the independent radicals and their difference,
    // then the negations, a root and a parent using that root twice.
    let x = &root * &root;
    let mut limits = Limits::new(16);
    limits.max_nodes = 1029;
    assert_eq!(x.decide_sign(limits).evaluation.stop, Stop::Work);
    limits.max_nodes = 1031;
    limits.max_scratch = 1030;
    assert_eq!(x.decide_sign(limits).evaluation.stop, Stop::Work);
    limits.max_scratch = 1031;
    let decision = x.decide_sign(limits);
    assert_eq!(decision.evaluation.work.nodes, 1031);
    assert_eq!(decision.evaluation.work.scratch, 1031);
    assert_eq!(decision.result()?.value, Equal);
    Ok(())
}
