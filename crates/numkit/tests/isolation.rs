//! Algebraic root counts and coverage across subdivision limits.
#![cfg(feature = "alloc")]

use numkit::{Ball, Context, ConversionError, Decimal, Interval, IsolationStop, Polynomial};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn simple_roots_with_shared_endpoints() -> Result {
    // x³ - x vanishes at both endpoints and at the very first split point.
    let c = [0, 1, 0, -1, 0].map(Decimal::from);
    let domain = Ball::new(Decimal::ZERO, Decimal::ONE)?.interval_with(&mut Context::new(10)?)?;
    let p = Polynomial::new(&c);
    for limit in 0..=16 {
        let r = p.isolate_roots(domain.clone(), limit)?;
        assert!(r.splits <= limit);
        for x in [-1, 0, 1].map(Decimal::from) {
            assert!(
                r.simple
                    .iter()
                    .chain(&r.unresolved)
                    .any(|i| i.contains(x.clone()))
            );
        }
        if r.stop == IsolationStop::Complete {
            assert_eq!(r.simple.len(), 3);
            assert!(r.simple.iter().all(Interval::is_singleton));
            assert!(r.unresolved.is_empty());
        } else {
            assert_eq!(r.stop, IsolationStop::Limit);
            assert_eq!(r.splits, limit);
            assert!(limit < 16);
        }
    }
    Ok(())
}

#[test]
fn two_irrational_roots_and_no_real_roots() -> Result {
    let domain = Interval::new((-2).into(), 2.into())?;
    for (k, count) in [(-2, 2), (2, 0)] {
        let c = [1, 0, k].map(Decimal::from);
        let p = Polynomial::new(&c);
        let r = p.isolate_roots(domain.clone(), 12)?;
        assert_eq!(r.stop, IsolationStop::Complete);
        assert_eq!(r.simple.len(), count);
        for i in r.simple {
            let (lo, hi) = i.into_bounds();
            let mut cx = Context::UNLIMITED;
            let two = Decimal::from(2);
            assert_ne!(cx.mul(&lo, &lo) < two, cx.mul(&hi, &hi) < two);
            let bracket = p.root(lo, hi, 16)?;
            assert!(bracket.lower < bracket.upper);
        }
    }
    Ok(())
}

#[test]
fn multiple_zero_and_exhaustion_are_explicit() -> Result {
    // (x-1)² has no sign change.
    let c = [1, -2, 1].map(Decimal::from);
    let p = Polynomial::new(&c);
    let one = Interval::singleton(Decimal::ONE)?;
    let r = p.isolate_roots(one.clone(), 0)?;
    assert_eq!(r.stop, IsolationStop::Multiple);
    assert_eq!(r.unresolved, [one]);
    let domain = Interval::new(Decimal::ZERO, 2.into())?;
    for limit in [0, 1, 15, 40] {
        let r = p.isolate_roots(domain.clone(), limit)?;
        assert_eq!(r.stop, IsolationStop::Limit);
        assert_eq!(r.splits, limit);
        assert!(r.simple.is_empty());
        assert!(r.unresolved.iter().any(|i| i.contains(Decimal::ONE)));
    }
    Ok(())
}

#[test]
fn constant_and_invalid_inputs() -> Result {
    let x = Interval::singleton(Decimal::ZERO)?;
    for c in [&[][..], &[Decimal::ZERO]] {
        let r = Polynomial::new(c).isolate_roots(x.clone(), 0)?;
        assert_eq!(r.stop, IsolationStop::Everywhere);
        assert_eq!(r.unresolved, core::slice::from_ref(&x));
    }
    let r = Polynomial::new(&[Decimal::ONE]).isolate_roots(x.clone(), 0)?;
    assert_eq!(r.stop, IsolationStop::Complete);
    assert!(r.simple.is_empty());
    assert_eq!(
        Polynomial::new(&[Decimal::NAN]).isolate_roots(x, 0),
        Err(ConversionError::NonFinite)
    );
    Ok(())
}

#[test]
fn mixed_multiplicities() -> Result {
    // (x-1)²(x+1) has a simple root at -1 and a double root at +1.
    let c = [1, -1, -1, 1].map(Decimal::from);
    let domain = Interval::new((-2).into(), 2.into())?;
    let r = Polynomial::new(&c).isolate_roots(domain, 32)?;
    assert_eq!(r.stop, IsolationStop::Limit);
    assert_eq!(r.simple.len(), 1);
    assert!(r.simple[0].contains((-1).into()));
    assert!(r.unresolved.iter().any(|i| i.contains(Decimal::ONE)));
    Ok(())
}
