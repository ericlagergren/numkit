//! Signed endpoint integrals with power envelopes in increasing orientation.
use numkit::{Context, Decimal as D, Rational as Q};
use numkit_real::{Bounds, EndpointPower, ImproperStop, RealError, integrate_endpoint};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn power(envelope: Bounds, numerator: u32, denominator: u32) -> EndpointPower {
    EndpointPower {
        envelope,
        numerator,
        denominator,
    }
}

fn signed(x: Bounds, negative: bool) -> Result<Bounds, RealError> {
    Ok(if negative { x.try_neg()? } else { x })
}

// Compute |x−e| without assuming the endpoint distance is representable.
fn distance(x: &D, e: &D, cx: &mut Context) -> Result<Bounds, RealError> {
    let (a, b) = if x < e { (x, e) } else { (e, x) };
    Ok(Bounds::singleton(b.clone())?.sub_with(&Bounds::singleton(a.clone())?, cx)?)
}

#[test]
fn inverse_square_root_on_both_sides() -> Test {
    // Integrate ±1/√|x−3| up to distance 1. The exact integral is ±2.
    let e = D::from(3);
    for left in [true, false] {
        let initial = if left {
            Bounds::new(D::new(325, 2), D::from(4))?
        } else {
            Bounds::new(D::from(2), D::new(275, 2))?
        };
        for negative in [true, false] {
            for loose in [true, false] {
                for budget in [0, 4, 24] {
                    let target = D::new(1, 3);
                    let (mut finite, mut tails) = (0, 0);
                    let r = integrate_endpoint(
                        &initial,
                        &e,
                        18,
                        &target,
                        budget,
                        |x, mut cx| {
                            finite += 1;
                            let (a, b) = x.as_bounds();
                            assert!(a < b);
                            assert!(if left { a > &e } else { b < &e });
                            let (near, far) = if left { (a, b) } else { (b, a) };
                            let low = distance(near, &e, &mut cx)?.sqrt_with(&mut cx)?;
                            let high = distance(far, &e, &mut cx)?.sqrt_with(&mut cx)?;
                            let delta = high.sub_with(&low, &mut cx)?;
                            signed(delta.add_with(&delta, &mut cx)?, negative)
                        },
                        |cutoff, mut cx| {
                            tails += 1;
                            assert!(if left { cutoff > &e } else { cutoff < &e });
                            let root = distance(cutoff, &e, &mut cx)?.sqrt_with(&mut cx)?;
                            let mut envelope =
                                Bounds::singleton(D::ONE)?.div_with(&root, &mut cx)?;
                            if loose {
                                envelope = Bounds::new(D::ZERO, envelope.into_bounds().1)?;
                            }
                            Ok(power(signed(envelope, negative)?, 1, 2))
                        },
                    )?;
                    assert_eq!(finite, 1 + 2 * r.splits + r.extensions);
                    assert_eq!(tails, 1 + r.extensions);
                    assert_eq!(r.splits, 0);
                    assert!(r.bounds.contains(D::from(if negative { -2 } else { 2 })));
                    let meets = r.bounds.width_with(&mut Context::new(18)?)? <= target;
                    assert_eq!(r.stop == ImproperStop::Target, meets);
                    if loose {
                        assert_eq!(r.extensions, budget.min(20));
                        assert_eq!(meets, budget >= 20);
                    } else {
                        assert_eq!(r.extensions, 0);
                        assert!(meets);
                    }
                    // At each cutoff check the tail and finite part separately
                    // by squaring exact rational bounds against 4|c−e|.
                    let t = (&r.cutoff - &e).abs().to_rational()? * Q::from_integer(4);
                    let tail = signed(r.tail, negative)?;
                    let area = signed(r.finite, negative)?;
                    let two = Q::from_integer(2);
                    let (l, h) = tail.as_bounds();
                    let (a, b) = area.as_bounds();
                    for (x, y) in [
                        (l.to_rational()?, h.to_rational()?),
                        (&two - b.to_rational()?, &two - a.to_rational()?),
                    ] {
                        assert!(x <= Q::ZERO || &x * &x <= t);
                        assert!(y >= Q::ZERO && &y * &y >= t);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn length_rounding_sign_and_nearly_divergent_exponents() -> Test {
    let u = D::new(1, 3);
    let v = D::new(1235, 3);
    let length = Q::new(617, 500)?;
    for (endpoint, cutoff) in [(&u, &v), (&v, &u)] {
        for coefficient in [-3, 3] {
            let envelope = Bounds::singleton(D::from(coefficient))?;
            for (a, b) in [(0, 1), (1, 2), (2, 3), (17, 19), (u32::MAX - 1, u32::MAX)] {
                let tail = power(envelope.clone(), a, b);
                let expected = &length
                    * Q::from_integer(i128::from(coefficient))
                    * Q::new(i128::from(b), u128::from(b - a))?;
                for p in [1, 2, 17] {
                    let bound = tail.integral_between(endpoint, cutoff, p)?;
                    let (lo, hi) = bound.as_bounds();
                    assert!(lo.to_rational()? <= expected && expected <= hi.to_rational()?);
                    if (a, b, p) == (1, 2, 2) {
                        // At two digits the length needs both 1.2 and 1.3.
                        let positive = Bounds::new(D::new(72, 1), D::new(78, 1))?;
                        assert_eq!(bound, signed(positive, coefficient < 0)?);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn cancellation_stalls_and_interrupted_extensions() -> Test {
    let x = Bounds::new(D::ONE, D::from(2))?;
    // f(x)=1/√x on (0,1] followed by −2 on (1,2].
    let cancel = integrate_endpoint(
        &x,
        &D::ZERO,
        4,
        &D::ZERO,
        0,
        |_, _| Ok(Bounds::singleton(D::from(-2))?),
        |_, _| Ok(power(Bounds::singleton(D::ONE)?, 1, 2)),
    )?;
    assert_eq!(cancel.stop, ImproperStop::Target);
    assert_eq!(cancel.bounds, Bounds::singleton(D::ZERO)?);

    let envelope = Bounds::new(D::ZERO, D::ONE)?;
    let mut calls = 0;
    let failed = integrate_endpoint(
        &x,
        &D::ZERO,
        8,
        &D::ZERO,
        12,
        |_, _| Ok(Bounds::singleton(D::ZERO)?),
        |_, _| {
            calls += 1;
            if calls == 2 {
                return Err(RealError::Unresolved);
            }
            Ok(power(envelope.clone(), 1, 2))
        },
    )?;
    assert_eq!(failed.stop, ImproperStop::Unresolved);
    assert_eq!(failed.extensions, 0);
    assert_eq!(failed.cutoff, D::ONE);
    assert_eq!(failed.bounds, Bounds::new(D::ZERO, D::from(2))?);

    // The mean rounds to the singular endpoint itself. A new slab
    // must never be attempted, even with budget to spare.
    let near = Bounds::new(D::new(1001, 3), D::from(2))?;
    let stuck = integrate_endpoint(
        &near,
        &D::ONE,
        2,
        &D::ZERO,
        255,
        |p, _| {
            assert_eq!(p, &near);
            Ok(Bounds::singleton(D::ZERO)?)
        },
        |_, _| Ok(power(envelope.clone(), 1, 2)),
    )?;
    assert_eq!(stuck.stop, ImproperStop::Stalled);
    assert_eq!(stuck.cutoff, D::new(1001, 3));
    Ok(())
}

#[test]
fn endpoint_domain_and_work_limits() -> Test {
    let x = Bounds::new(D::ZERO, D::ONE)?;
    let invalid = |e: &D, p, budget| {
        integrate_endpoint(
            &x,
            e,
            p,
            &D::ZERO,
            budget,
            |_, _| panic!("invalid input reached panel"),
            |_, _| panic!("invalid input reached envelope"),
        )
    };
    for e in [D::ZERO, D::new(5, 1), D::ONE, D::NAN, D::INFINITY] {
        assert_eq!(invalid(&e, 8, 0), Err(RealError::Domain));
    }
    assert_eq!(invalid(&D::new(1, -16385), 8, 0), Err(RealError::Limit));
    for (p, budget) in [(0, 0), (4097, 0), (8, 256)] {
        assert_eq!(invalid(&-D::ONE, p, budget), Err(RealError::Limit));
    }
    for (a, b) in [(0, 0), (1, 1), (2, 1), (u32::MAX, u32::MAX)] {
        let tail = power(x.clone(), a, b);
        assert_eq!(
            tail.integral_between(&D::ZERO, &D::ONE, 24),
            Err(RealError::Domain)
        );
    }
    let valid = power(x, 1, 2);
    assert_eq!(
        valid.integral_between(&D::ONE, &D::ONE, 2),
        Err(RealError::Domain)
    );
    assert_eq!(
        valid.integral_between(&D::ONE, &D::INFINITY, 2),
        Err(RealError::Domain)
    );
    Ok(())
}
