//! Signed derivative remainders for inverse sine and cosine families.
use numkit::{
    Ball, Context, Decimal as D, Rational,
    real::{BallPolynomial as Poly, Bounds, RealError},
};

use crate::arb_series;

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn exact(x: D) -> Test<Ball<D>> {
    Ok(Ball::new(x, D::ZERO)?)
}

fn point(x: i32) -> Test<Ball<D>> {
    exact(D::from(x))
}

fn line() -> Test<Poly> {
    Ok(Poly::new(&[point(1)?, point(0)?])?)
}

#[test]
fn arb_quintic_coefficients_values_and_tails() -> Test {
    let quintic = |constant| -> Test<Poly> {
        Ok(Poly::new(&[
            Ball::new(D::ZERO, D::new(3125, 5))?,
            point(0)?,
            point(0)?,
            Ball::new(D::ZERO, D::new(625, 4))?,
            Ball::new(D::ZERO, D::new(125, 3))?,
            Ball::new(D::new(constant, 3), D::new(625, 4))?,
        ])?)
    };
    let p = quintic(375)?;
    let shifted = quintic(1375)?;
    let domain = Bounds::new(-D::ONE, D::new(75, 2))?;
    for digits in [1, 12, 50] {
        for order in [0, 2, 5, 8] {
            let s = p.truncated_asin_on(order, &domain, digits)?;
            let c = p.truncated_acos_on(order, &domain, digits)?;
            let h = p.truncated_asinh_on(order, &domain, digits)?;
            let a = shifted.truncated_acosh_on(order, &domain, digits)?;
            assert_eq!(s.polynomial(), &p.asin_series_at(order, digits)?);
            assert_eq!(c.polynomial(), &p.acos_series_at(order, digits)?);
            assert_eq!(h.polynomial(), &p.asinh_series_at(order, digits)?);
            assert_eq!(a.polynomial(), &shifted.acosh_series_at(order, digits)?);
            let models = [("asin", &s), ("acos", &c), ("asinh", &h), ("acosh", &a)];
            for (_, m) in models {
                assert_eq!(m.domain(), &domain);
            }
            arb_series::check(&models, include_str!("inverse_sine_series.txt"), order)?;
        }
    }
    Ok(())
}

#[test]
fn odd_coefficients_and_real_continuation() -> Test {
    let x = line()?;
    // Integrate the binomial expansions of (1 ± x²)^(-1/2).
    let s = x.asin_series_at(10, 30)?;
    let c = x.acos_series_at(10, 30)?;
    let h = x.asinh_series_at(10, 30)?;
    for (k, (a, b)) in [(1, 1), (1, 6), (3, 40), (5, 112), (35, 1152)]
        .into_iter()
        .enumerate()
    {
        let signed = if k % 2 == 0 { a } else { -a };
        for (f, numerator) in [(&s, a), (&c, -a), (&h, signed)] {
            let expected = Rational::new(numerator, b)?;
            let mut terms = f.coefficients().iter().rev().skip(2 * k);
            if k != 0 {
                assert_eq!(terms.next(), Some(&point(0)?));
            } else {
                let _ = terms.next();
            }
            let term = terms.next().ok_or("missing odd coefficient")?;
            let (lo, hi) = term
                .interval_with(&mut { Context::UNLIMITED })?
                .into_bounds();
            assert!(lo.to_rational()? <= expected && expected <= hi.to_rational()?);
        }
    }
    // The real path to x = 2 is regular despite the branch point of the
    // reciprocal square root at x = i.
    let two = Bounds::singleton(D::from(2))?;
    let m = x.truncated_asinh_on(1, &two, 24)?;
    assert!(m.tail().as_bounds().1 < &D::ZERO);
    assert!(
        m.bounds_at(24, 0)?
            .encloses(Bounds::new(D::new(14436354, 7), D::new(14436355, 7))?)
    );
    let neg = x.truncated_asinh_on(1, &two.try_neg()?, 24)?;
    assert_eq!(neg.tail(), &m.tail().clone().try_neg()?);
    let wide = Bounds::new(D::from(-2), D::from(2))?;
    assert!(x.truncated_asinh_on(3, &wide, 24)?.tail().contains_zero());
    Ok(())
}

#[test]
fn degree_255_term_is_retained() -> Test {
    // P = 3/5 + (x^63+x^64)/8. D = 1−P² has D₀ = 16/25 and
    // D₁₂₈ = −1/64. R through degree 63 is 5/4 + (75/512)x^63.
    let mut terms = vec![point(0)?; 65];
    terms[0] = exact(D::new(125, 3))?;
    terms[1] = terms[0].clone();
    terms[64] = exact(D::new(6, 1))?;
    let p = Poly::new(&terms)?;
    let one = Bounds::singleton(D::ONE)?;
    let a = p.truncated_asin_on(64, &one, 30)?;
    let c = p.truncated_acos_on(64, &one, 30)?;
    assert_eq!(a.tail(), &c.tail().clone().try_neg()?);
    // At x = 1 the path factor is [1,256/111]. Direct rational
    // summation gives these endpoints. Omitting the last term would
    // reduce the upper endpoint below 0.08330.
    let (lo, hi) = a.tail().as_bounds();
    let l = Rational::new(2324695944706475, 49885150489608192)?;
    let u = Rational::new(1805289776408975, 21629889470103552)?;
    assert!(lo.to_rational()? <= l && u <= hi.to_rational()?);
    assert!(lo > &D::new(46600960844865, 15) && hi < &D::new(83462737010479, 15));
    Ok(())
}

#[test]
fn exact_endpoints_and_nonconstant_refusals() -> Test {
    let one = Bounds::singleton(D::ONE)?;
    let zero = Bounds::singleton(D::ZERO)?;
    let x = line()?;
    let empty = Poly::new(&[])?;
    let constant = Poly::new(&[point(1)?])?;
    assert_eq!(constant.acos_series_at(64, 24)?, empty);
    assert_eq!(constant.acosh_series_at(64, 24)?, empty);
    for sign in [-1, 1] {
        let endpoint = Poly::new(&[point(sign)?])?;
        let angle = endpoint.truncated_asin_on(4, &one, 16)?;
        assert_eq!(angle.tail(), &zero);
        assert!(!angle.bounds_at(16, 0)?.contains_zero());
        let edge = Poly::new(&[point(1)?, point(sign)?])?;
        assert_eq!(edge.asin_series_at(0, 24), Err(RealError::Unresolved));
        assert_eq!(edge.acos_series_at(1, 24), Err(RealError::Unresolved));
        let outside = Poly::new(&[point(2 * sign)?])?;
        assert_eq!(outside.asin_series_at(2, 24), Err(RealError::Domain));
        assert_eq!(outside.acos_series_at(0, 24), Err(RealError::Domain));
        let partial = Poly::new(&[Ball::new(D::from(sign), D::new(5, 1))?])?;
        assert_eq!(partial.asin_series_at(2, 24), Err(RealError::Unresolved));
        assert_eq!(partial.acos_series_at(0, 24), Err(RealError::Unresolved));
        let d = Bounds::singleton(D::from(sign))?;
        assert_eq!(x.truncated_asin_on(3, &d, 24), Err(RealError::Unresolved));
        assert_eq!(x.truncated_acos_on(3, &d, 24), Err(RealError::Unresolved));
    }
    let touching = Poly::new(&[point(1)?, point(1)?])?;
    assert_eq!(touching.acosh_series_at(3, 24), Err(RealError::Unresolved));
    let partial = Poly::new(&[Ball::new(D::ONE, D::new(5, 1))?])?;
    assert_eq!(partial.acosh_series_at(0, 24), Err(RealError::Unresolved));
    assert_eq!(empty.acosh_series_at(0, 24), Err(RealError::Domain));
    assert_eq!(x.truncated_asinh_on(3, &zero, 24)?.tail(), &zero);
    Ok(())
}

#[test]
fn path_crossing_or_rounding_can_reach_a_branch_point() -> Test {
    let one = Bounds::singleton(D::ONE)?;
    // The endpoints are regular. The midpoint is outside the domain.
    let circular = Poly::new(&[point(-8)?, point(8)?, point(0)?])?;
    let hyperbolic = Poly::new(&[point(8)?, point(-8)?, point(2)?])?;
    for n in [0, 2] {
        assert_eq!(
            circular.truncated_asin_on(n, &one, 12),
            Err(RealError::Unresolved)
        );
        assert_eq!(
            circular.truncated_acos_on(n, &one, 12),
            Err(RealError::Unresolved)
        );
        assert_eq!(
            hyperbolic.truncated_acosh_on(n, &one, 12),
            Err(RealError::Unresolved)
        );
    }
    let x = line()?;
    let near = Bounds::singleton("0.9999999999999999999999999999999999999999".parse()?)?;
    assert_eq!(x.truncated_asin_on(2, &near, 1), Err(RealError::Unresolved));
    assert!(x.truncated_asin_on(2, &near, 24).is_ok());
    Ok(())
}

#[test]
fn tiny_values_and_limits() -> Test {
    let empty = Poly::new(&[])?;
    let zero = Bounds::singleton(D::ZERO)?;
    assert_eq!(empty.asin_series_at(64, 4096)?, empty);
    assert_eq!(empty.asinh_series_at(64, 4096)?, empty);
    for s in [-1, 1] {
        let tiny = Poly::new(&[exact(D::new(s, 500))?])?;
        for p in [tiny.asin_series_at(0, 12)?, tiny.asinh_series_at(0, 12)?] {
            let c = p.coefficients().first().ok_or("tiny term lost")?;
            let b = c.interval_with(&mut { Context::UNLIMITED })?;
            assert!(b.contains(D::new(s, 500)) && !b.contains_zero());
        }
    }
    assert_eq!(empty.asin_series_at(65, 4097)?, empty);
    for (order, digits) in [
        (i32::MAX as usize, 16),
        (1, 0),
        (4, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(empty.asin_series_at(order, digits), Err(RealError::Limit));
        assert_eq!(empty.acos_series_at(order, digits), Err(RealError::Limit));
        assert_eq!(empty.asinh_series_at(order, digits), Err(RealError::Limit));
        assert_eq!(empty.acosh_series_at(order, digits), Err(RealError::Limit));
        assert_eq!(
            empty.truncated_asinh_on(order, &zero, digits),
            Err(RealError::Limit)
        );
    }
    Ok(())
}
