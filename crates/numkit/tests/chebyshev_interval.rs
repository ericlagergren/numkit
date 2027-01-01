//! Directed bounds on values and slopes throughout intervals and balls.
#![cfg(all(feature = "poly", feature = "solve"))]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Interval, MAX_EXPONENT, MAX_PRECISION,
    Rational as Q, RationalPolynomial as P, Rounding, Status, orthogonal::ChebyshevSeries,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type I = Interval<D>;

fn basis(n: usize) -> Vec<Q> {
    let mut c = vec![Q::ONE];
    c.resize(n + 1, Q::ZERO);
    c
}

fn check(i: &I, x: &Q) -> Test {
    let (a, b) = i.as_bounds();
    assert!(
        &a.to_rational()? <= x && x <= &b.to_rational()?,
        "{x} outside {i}"
    );
    Ok(())
}

fn endpoints(b: &Ball<D>) -> Result<I, ConversionError> {
    b.interval_with(&mut { Context::UNLIMITED })
}

#[test]
fn exact_power_basis_samples() -> Test {
    let mut count = 0;
    for n in [1, 2, 4, 7, 11, 16] {
        let c = (0..=n)
            .map(|i| Q::new((i * i + 3 * n) % 13 - 6, 1 + (i % 5) as u128))
            .collect::<Result<Vec<_>, _>>()?;
        let s = ChebyshevSeries::new(&c)?;
        let poly = P::from_chebyshev(&c);
        for (a, b) in [
            (-13, -10),
            (-9, -8),
            (-8, 8),
            (-7, -5),
            (-2, 1),
            (0, 0),
            (3, 4),
            (5, 5),
            (6, 8),
            (8, 9),
            (11, 13),
        ] {
            let x = I::new(
                Q::new(a, 8)?.to_decimal_exact()?,
                Q::new(b, 8)?.to_decimal_exact()?,
            )?;
            let ball = Ball::new(
                Q::new(a + b, 16)?.to_decimal_exact()?,
                Q::new(b - a, 16)?.to_decimal_exact()?,
            )?;
            assert_eq!(endpoints(&ball)?, x);
            for p in [1, 4, 17] {
                let mut cx = Context::new(p)?;
                let (v, d) = s.evaluate_interval_with_derivative(&x, &mut cx)?;
                let (u, e) = s.evaluate_ball_with_derivative(&ball, &mut cx)?;
                assert_eq!(s.evaluate_interval_with(&x, &mut cx)?, v);
                assert_eq!(s.evaluate_ball_with(&ball, &mut cx)?, u);
                let (u, e) = (endpoints(&u)?, endpoints(&e)?);
                assert!(u.encloses(v.clone()) && e.encloses(d.clone()));
                for j in 0..=8 {
                    let t = Q::new(a * (8 - j) + b * j, 64)?;
                    let (value, slope) = poly.evaluate_with_derivative(&t);
                    check(&v, &value)?;
                    check(&d, &slope)?;
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 1782);
    Ok(())
}

#[test]
fn exact_range_and_point() -> Test {
    // x² and 2x on a symmetric interval.
    let c = [Q::new(1, 2)?, Q::ZERO, Q::new(1, 2)?];
    let s = ChebyshevSeries::new(&c)?;
    let mut cx = Context::UNLIMITED;
    let x = I::new(D::new(-5, 1), D::new(5, 1))?;
    assert_eq!(
        s.evaluate_interval_with_derivative(&x, &mut cx)?,
        (I::new(D::ZERO, D::new(25, 2))?, I::new(-D::ONE, D::ONE)?)
    );
    let point = Ball::new(D::new(-125, 3), D::ZERO)?;
    let (value, slope) = s.evaluate_ball_with_derivative(&point, &mut cx)?;
    assert_eq!(value.into_parts(), (D::new(15625, 6), D::ZERO));
    assert_eq!(slope.into_parts(), (D::new(-25, 2), D::ZERO));
    Ok(())
}

#[test]
fn near_the_extrema_and_beyond() -> Test {
    let c = basis(64);
    let s = ChebyshevSeries::new(&c)?;
    let mut cx = Context::new(6)?;
    for sign in [-1, 1] {
        let one = D::from(sign);
        let inner = D::new(99999 * sign, 5);
        let x = I::singleton(one.clone())?.hull(I::singleton(inner.clone())?);
        let (value, slope) = s.evaluate_interval_with_derivative(&x, &mut cx)?;
        // The mean-value bound has radius 64² · 10⁻⁵ about T₆₄(±1)=1.
        assert_eq!(value, I::new(D::new(95904, 5), D::ONE)?);
        assert_eq!(slope.width_with(&mut cx)?, D::new(5592, 2));
        assert!(slope.contains(D::from(sign * 4096)));
        for x in [one, inner] {
            let q = x.to_rational()?;
            let (v, d) = s.evaluate_with_derivative(&q);
            check(&value, &v)?;
            check(&slope, &d)?;
            let exact_x = I::singleton(x)?;
            let (v2, d2) = s.evaluate_interval_with_derivative(&exact_x, &mut cx)?;
            assert!(v2.width_with(&mut cx)? <= D::new(1, 6));
            assert!(d2.width_with(&mut cx)? <= D::new(1, 2));
            check(&v2, &v)?;
            check(&d2, &d)?;
        }
    }
    Ok(())
}

#[test]
fn no_unit_caps_for_a_partial_or_outside_interval() -> Test {
    let c = basis(5);
    let s = ChebyshevSeries::new(&c)?;
    for sign in [-1, 1] {
        let end = D::new(100002 * sign, 5);
        let (v, d) = s.evaluate_with_derivative(&end.to_rational()?);
        assert!(d > Q::from_integer(25));
        assert!(&v * Q::from_integer(sign) > Q::ONE);
        for a in [99999, 100001] {
            let x = I::singleton(D::new(a * sign, 5))?.hull(I::singleton(end.clone())?);
            let (value, slope) = s.evaluate_interval_with_derivative(&x, &mut Context::new(7)?)?;
            check(&value, &v)?;
            check(&slope, &d)?;
        }
        let ball = Ball::new(D::from(sign), D::new(2, 5))?;
        let (value, slope) = s.evaluate_ball_with_derivative(&ball, &mut Context::new(3)?)?;
        check(&endpoints(&value)?, &v)?;
        check(&endpoints(&slope)?, &d)?;
    }
    Ok(())
}

#[test]
fn empty_constant_and_zero_padding_skip_an_unrepresentable_input() -> Test {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let x = I::singleton(huge.clone())?;
    let b = Ball::new(huge, D::ONE)?;
    let mut cx = Context::new(3)?.with_exponents(0, 0)?.with_clamp(true);
    let terms = [Q::ZERO, Q::ZERO, Q::from_integer(3)];
    for (c, constant) in [(&[][..], D::ZERO), (&terms[..], D::from(3))] {
        let s = ChebyshevSeries::new(c)?;
        let (v, d) = s.evaluate_interval_with_derivative(&x, &mut cx)?;
        assert_eq!(v, I::singleton(constant.clone())?);
        assert_eq!(d, I::singleton(D::ZERO)?);
        assert_eq!(d.as_bounds().0.exponent(), -2);
        let (bv, bd) = s.evaluate_ball_with_derivative(&b, &mut cx)?;
        assert_eq!(bv.into_parts(), (constant, D::ZERO));
        assert_eq!(bd.into_parts(), (D::ZERO, D::ZERO));
        assert!(!cx.status().contains(Status::OVERFLOW));
    }
    Ok(())
}

#[test]
fn context_status_and_recentering() -> Test {
    let c = [Q::new(1, 3)?, Q::ZERO];
    let s = ChebyshevSeries::new(&c)?;
    let x = Ball::new(D::ONE, D::ZERO)?;
    let mut cx = Context::new(2)?.with_rounding(Rounding::ZeroFiveUp);
    cx.raise(Status::OVERFLOW);
    cx.traps = Status::INEXACT;
    let (v, d) = s.evaluate_interval_with_derivative(&endpoints(&x)?, &mut cx)?;
    assert_eq!(v, I::new(D::new(33, 2), D::new(34, 2))?);
    assert_eq!(d, v);
    let (value, slope) = s.evaluate_ball_with_derivative(&x, &mut cx)?;
    // 0.335 rounds to an even center 0.34. The radius must cover 0.33.
    assert_eq!(value, slope);
    assert_eq!(value.into_parts(), (D::new(34, 2), D::new(1, 2)));
    assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
    assert_eq!(cx.precision(), 2);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(
        cx.status()
            .contains(Status::OVERFLOW | Status::INEXACT | Status::ROUNDED)
    );
    let mut exact = Context::UNLIMITED;
    assert_eq!(
        s.evaluate_ball_with(&x, &mut exact),
        Err(ConversionError::Invalid)
    );
    assert!(exact.status().contains(Status::INVALID_OPERATION));
    Ok(())
}

#[test]
fn restricted_exponents_and_guard_limit() -> Test {
    let c = basis(4);
    let s = ChebyshevSeries::new(&c)?;
    let x = I::singleton(D::ONE)?;
    let mut cx = Context::new(1)?.with_exponents(0, 0)?;
    assert_eq!(s.evaluate_interval_with(&x, &mut cx)?, x);
    // The value fits at one digit but T′₄(1) = 16 overflows.
    assert_eq!(
        s.evaluate_interval_with_derivative(&x, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::OVERFLOW));

    let tiny = [Q::new(-1, 1_000_000)?, Q::ZERO];
    let small = ChebyshevSeries::new(&tiny)?;
    let mut cx = Context::new(3)?.with_exponents(-1, 1)?;
    let (value, slope) = small.evaluate_interval_with_derivative(&x, &mut cx)?;
    assert_eq!(value, I::new(D::new(-1, 3), D::ZERO)?);
    assert_eq!(slope, value);
    assert!(cx.status().contains(Status::UNDERFLOW | Status::INEXACT));
    // Empty input coefficients avoid any untrusted large division.
    let mut cx = Context::new(MAX_PRECISION)?;
    let empty = ChebyshevSeries::new(&[])?;
    assert_eq!(
        empty.evaluate_interval_with(&x, &mut cx)?,
        I::singleton(D::ZERO)?
    );
    assert_eq!(cx.precision(), MAX_PRECISION);
    Ok(())
}
