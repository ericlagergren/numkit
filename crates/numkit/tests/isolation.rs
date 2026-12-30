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

#[test]
fn closed_brackets_exclude_other_endpoint_roots() -> Result {
    // −0.01 x (x − 0.25) (x − 1), with one interior variation.
    let c = ["-0", "-1e-2", "0.0125", "-0.002500", "-0e-9000"]
        .map(str::parse::<Decimal>)
        .into_iter()
        .collect::<core::result::Result<Vec<_>, _>>()?;
    let p = Polynomial::new(&c);
    let domain = Interval::new("-0e-9000".parse()?, "1.00".parse()?)?;
    for limit in 0..=2 {
        let cover = p.isolate_roots(domain.clone(), limit)?;
        assert_eq!(cover.splits, limit);
        assert!(cover.simple.iter().all(Interval::is_singleton));
        for root in [Decimal::ZERO, Decimal::new(25, 2), Decimal::ONE] {
            let found = cover
                .simple
                .iter()
                .filter(|r| r.contains(root.clone()))
                .count();
            assert!(found <= 1);
            assert!(found == 1 || cover.unresolved.iter().any(|r| r.contains(root.clone())));
        }
        if limit == 2 {
            assert_eq!(cover.stop, IsolationStop::Complete);
            assert_eq!(cover.simple.len(), 3);
        } else {
            assert_eq!(cover.stop, IsolationStop::Limit);
        }
    }
    Ok(())
}

#[test]
fn odd_multiplicity_is_not_a_simple_sign_change() -> Result {
    // (3x − 1)³ (x + 1) has a triple root that no decimal split can hit.
    let c = [27, 0, -18, 8, -1].map(Decimal::from);
    let domain = Interval::new((-2).into(), 2.into())?;
    let r = Polynomial::new(&c).isolate_roots(domain, 48)?;
    assert_eq!(r.stop, IsolationStop::Limit);
    assert_eq!(r.simple.len(), 1);
    assert!(r.simple[0].contains((-1).into()));
    assert_eq!(r.unresolved.len(), 1);
    let (lo, hi) = r.unresolved[0].as_bounds();
    let mut cx = Context::UNLIMITED;
    assert!(
        cx.mul(lo, &Decimal::from(3)) < Decimal::ONE
            && cx.mul(hi, &Decimal::from(3)) > Decimal::ONE
    );
    Ok(())
}

#[test]
fn close_roots_on_a_negative_decimal_domain() -> Result {
    // (x + 0.2)(x + 0.200000000001).
    let c = [
        Decimal::ONE,
        "0.400000000001".parse()?,
        "0.0400000000002".parse()?,
    ];
    let domain = Interval::new("-0.3".parse()?, "-0.10".parse()?)?;
    let r = Polynomial::new(&c).isolate_roots(domain, 64)?;
    assert_eq!(r.stop, IsolationStop::Complete);
    assert_eq!(r.simple.len(), 2);
    for root in ["-0.2", "-0.200000000001"] {
        let x: Decimal = root.parse()?;
        assert_eq!(r.simple.iter().filter(|i| i.contains(x.clone())).count(), 1);
    }
    Ok(())
}

#[test]
fn horner_fallback_preserves_coverage() -> Result {
    let domain = Interval::new(Decimal::ONE, 2.into())?;
    let mut high = vec![Decimal::ZERO; 66];
    high[0] = Decimal::ONE;
    high[65] = (-2).into();
    for c in [high, vec![Decimal::ONE, "-1e-5000".parse()?, (-2).into()]] {
        let r = Polynomial::new(&c).isolate_roots(domain.clone(), 0)?;
        assert_eq!(r.stop, IsolationStop::Complete);
        assert_eq!(r.simple, core::slice::from_ref(&domain));
    }
    Ok(())
}

#[test]
fn isolates_high_degree_and_wide_coefficients() -> Result {
    // x^80 - 2 on [1, 2] has one simple root at 2^(1/80).
    let domain = Interval::new(Decimal::ONE, 2.into())?;
    let mut c = vec![Decimal::ZERO; 81];
    c[0] = Decimal::ONE;
    c[80] = (-2).into();
    let r = Polynomial::new(&c).isolate_roots(domain.clone(), 0)?;
    assert_eq!(r.stop, IsolationStop::Complete);
    assert_eq!(r.simple, core::slice::from_ref(&domain));

    // x^71 - x on [-2, 2] has simple roots at -1, 0, and 1.
    let mut odd = vec![Decimal::ZERO; 72];
    odd[0] = Decimal::ONE;
    odd[70] = -Decimal::ONE;
    let wide_domain = Interval::new((-2).into(), 2.into())?;
    let r = Polynomial::new(&odd).isolate_roots(wide_domain, 16)?;
    assert_eq!(r.stop, IsolationStop::Complete);
    assert_eq!(r.simple.len(), 3);
    for root in [-1, 0, 1].map(Decimal::from) {
        assert_eq!(
            r.simple
                .iter()
                .filter(|i| i.is_singleton() && i.contains(root.clone()))
                .count(),
            1
        );
    }

    // x^2 - 10^-5000 x - 2 on [-2, 2] has coefficients spanning > 16,384 bits.
    let wide = [Decimal::ONE, Decimal::new(-1, 5000), (-2).into()];
    let r = Polynomial::new(&wide).isolate_roots(Interval::new((-2).into(), 2.into())?, 16)?;
    assert_eq!(r.stop, IsolationStop::Complete);
    assert_eq!(r.simple.len(), 2);
    let mut cx = Context::UNLIMITED;
    let mut eval = |x: &Decimal| {
        let x2 = cx.mul(x, x);
        let lin = cx.mul(&wide[1], x);
        let sum = cx.add(&x2, &lin);
        cx.add(&sum, &wide[2])
    };
    for bracket in &r.simple {
        let (lo, hi) = bracket.as_bounds();
        assert_ne!(eval(lo) < Decimal::ZERO, eval(hi) < Decimal::ZERO);
    }
    Ok(())
}
