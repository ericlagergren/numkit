//! Independent witnesses for the inverse tangent prefixes and signed remainders.
use numkit::{
    Ball, Context, Decimal as D, Rational,
    real::{BallPolynomial as Poly, Bounds, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn line() -> Test<Poly> {
    Ok(Poly::new(&[point(1)?, point(0)?])?)
}

#[test]
fn arb_coefficients_values_and_signed_errors() -> Test {
    let p = Poly::new(&[
        Ball::new(D::ZERO, D::new(3125, 5))?,
        point(0)?,
        point(0)?,
        Ball::new(D::ZERO, D::new(625, 4))?,
        Ball::new(D::ZERO, D::new(125, 3))?,
        Ball::new(D::new(625, 3), D::new(625, 4))?,
    ])?;
    let domain = Bounds::new(-D::ONE, D::new(75, 2))?;
    for digits in [1, 12, 50] {
        for order in [0, 2, 5, 8] {
            let t = p.truncated_atan_on(order, &domain, digits)?;
            let h = p.truncated_atanh_on(order, &domain, digits)?;
            assert_eq!(t.polynomial(), &p.atan_series_at(order, digits)?);
            assert_eq!(h.polynomial(), &p.atanh_series_at(order, digits)?);
            assert_eq!(t.domain(), &domain);
            assert_eq!(h.domain(), &domain);
            let mut checked = 0;
            for row in include_str!("inverse_tangent_series.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                let model = match cols.next() {
                    Some("atan") => &t,
                    Some("atanh") => &h,
                    _ => return Err("unknown function".into()),
                };
                let tag = cols.next().ok_or("tag")?;
                let i = cols.next().ok_or("index")?;
                let lo = cols.next().ok_or("lower")?.parse()?;
                let hi = cols.next().ok_or("upper")?.parse()?;
                let reference = Bounds::new(lo, hi)?;
                match tag {
                    "coeff" => {
                        let n = i.parse::<usize>()?;
                        if n > order {
                            continue;
                        }
                        let c = model
                            .polynomial()
                            .coefficients()
                            .iter()
                            .nth_back(n)
                            .ok_or("missing coefficient")?;
                        assert!(
                            c.interval_with(&mut { Context::UNLIMITED })?
                                .encloses(reference)
                        );
                    }
                    "value" => {
                        let x = Bounds::singleton(D::new(125 * i.parse::<i128>()?, 3))?;
                        assert!(model.bounds_on(&x, 32, 0)?.encloses(reference));
                    }
                    n if n.parse::<usize>()? == order => assert!(model.tail().encloses(reference)),
                    _ => continue,
                }
                checked += 1;
            }
            assert_eq!(checked, 2 * (order + 9));
        }
    }
    Ok(())
}

#[test]
fn odd_coefficients_and_real_continuation() -> Test {
    let x = line()?;
    for (p, alternating) in [
        (x.atan_series_at(12, 24)?, true),
        (x.atanh_series_at(12, 24)?, false),
    ] {
        assert_eq!(p.coefficients().len(), 12);
        for (k, coeff) in p.coefficients().iter().rev().enumerate() {
            if k % 2 == 0 {
                assert_eq!(coeff, &point(0)?);
                continue;
            }
            let sign = if alternating && k % 4 == 3 { -1 } else { 1 };
            let exact = Rational::new(sign, k as u128)?;
            let (lo, hi) = coeff
                .interval_with(&mut { Context::UNLIMITED })?
                .into_bounds();
            assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
        }
    }
    // ±2 lie outside atan's Taylor disk. The sign of the error
    // changes with the orientation of the integration segment.
    let two = Bounds::singleton(D::from(2))?;
    let half = Bounds::singleton(D::new(5, 1))?;
    let a = x.truncated_atan_on(1, &two, 24)?;
    let h = x.truncated_atanh_on(1, &half, 24)?;
    assert_eq!(
        x.truncated_atan_on(1, &two.try_neg()?, 24)?.tail(),
        &a.tail().clone().try_neg()?
    );
    assert_eq!(
        x.truncated_atanh_on(1, &half.try_neg()?, 24)?.tail(),
        &h.tail().clone().try_neg()?
    );
    // −8/3 ≤ atan(2) − 2 ≤ −8/15, 1/24 ≤ atanh(1/2) − 1/2 ≤ 1/18.
    assert!(
        a.tail()
            .encloses(Bounds::new(D::new(-266666, 5), D::new(-53334, 5))?)
    );
    assert!(Bounds::new(D::new(-266667, 5), D::new(-53333, 5))?.encloses(a.tail().clone()));
    assert!(
        h.tail()
            .encloses(Bounds::new(D::new(4167, 5), D::new(5555, 5))?)
    );
    assert!(Bounds::new(D::new(4166, 5), D::new(5556, 5))?.encloses(h.tail().clone()));
    Ok(())
}

#[test]
fn guard_covers_both_poles_and_the_full_segment() -> Test {
    let x = line()?;
    let one = Bounds::singleton(D::ONE)?;
    for s in [-1, 1] {
        for k in [s, 2 * s] {
            let pole = Poly::new(&[point(k)?])?;
            assert_eq!(pole.atanh_series_at(0, 24), Err(RealError::Domain));
            let d = Bounds::singleton(D::from(k))?;
            assert_eq!(x.truncated_atanh_on(8, &d, 24), Err(RealError::Unresolved));
        }
        let partial = Poly::new(&[Ball::new(D::from(s), D::new(25, 2))?])?;
        assert_eq!(partial.atanh_series_at(3, 24), Err(RealError::Unresolved));
        // P(0) = P(1) = 0 but P(1/2) = ±2.
        let p = Poly::new(&[point(-8 * s)?, point(8 * s)?, point(0)?])?;
        assert!(p.atanh_series_at(4, 24).is_ok());
        assert_eq!(
            p.truncated_atanh_on(0, &one, 24),
            Err(RealError::Unresolved)
        );
        assert!(p.truncated_atan_on(0, &one, 24).is_ok());
    }
    let near = Bounds::singleton("0.9999999999999999999999999999999999999999".parse()?)?;
    assert_eq!(
        x.truncated_atanh_on(1, &near, 1),
        Err(RealError::Unresolved)
    );
    assert!(x.truncated_atanh_on(1, &near, 32).is_ok());
    Ok(())
}

#[test]
fn circular_denominator_stays_positive_across_zero() -> Test {
    // A product of two independent copies of [−2, 2] would include
    // −1. The true square is nonnegative, also along the full path.
    let p = Poly::new(&[point(1)?, Ball::new(D::ZERO, D::from(2))?])?;
    let domain = Bounds::new(D::from(-3), D::from(3))?;
    let model = p.truncated_atan_on(1, &domain, 16)?;
    let coeff = model
        .polynomial()
        .coefficients()
        .first()
        .ok_or("linear term")?;
    let slope = coeff.interval_with(&mut { Context::UNLIMITED })?;
    assert_eq!(slope, Bounds::new(D::new(2, 1), D::ONE)?);
    assert!(model.tail().contains_zero());
    assert_eq!(p.atanh_series_at(1, 16), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn high_input_and_integrated_product() -> Test {
    // P = x^64/2. At order 63 the entire input belongs to the error.
    let mut terms = vec![point(0)?; 65];
    terms[0] = Ball::new(D::new(5, 1), D::ZERO)?;
    let p = Poly::new(&terms)?;
    let one = Bounds::singleton(D::ONE)?;
    let empty = Poly::new(&[])?;
    let a = p.truncated_atan_on(63, &one, 24)?;
    let h = p.truncated_atanh_on(63, &one, 24)?;
    assert_eq!(a.polynomial(), &empty);
    assert_eq!(h.polynomial(), &empty);
    assert_eq!(a.tail(), &Bounds::new(D::new(4, 1), D::new(5, 1))?);
    assert!(h.tail().contains(D::new(66666, 5)));
    assert_eq!(h.tail().as_bounds().0, &D::new(5, 1));

    // At order 64 only the degree-192 term of x D Q' survives.
    let a = p.truncated_atan_on(64, &one, 24)?;
    let h = p.truncated_atanh_on(64, &one, 24)?;
    assert_eq!(a.polynomial(), &p);
    assert_eq!(h.polynomial(), &p);
    assert!(
        a.tail()
            .encloses(Bounds::new(D::new(-4166, 5), D::new(-3334, 5))?)
    );
    assert!(a.tail().as_bounds().1 < &D::ZERO);
    assert!(
        h.tail()
            .encloses(Bounds::new(D::new(4167, 5), D::new(5555, 5))?)
    );
    assert!(h.tail().as_bounds().0 > &D::ZERO);
    Ok(())
}

#[test]
fn tiny_constants_zero_tails_and_limits() -> Test {
    let zero = Bounds::singleton(D::ZERO)?;
    let huge = Bounds::singleton(D::new(1, -30))?;
    let x = line()?;
    let empty = Poly::new(&[])?;
    assert_eq!(empty.atan_series_at(64, 4096)?, empty);
    assert_eq!(empty.atanh_series_at(64, 4096)?, empty);
    for s in [-1, 1] {
        let p = Poly::new(&[Ball::new(D::new(s, 500), D::ZERO)?])?;
        for model in [
            p.truncated_atan_on(2, &huge, 12)?,
            p.truncated_atanh_on(2, &huge, 12)?,
        ] {
            assert_eq!(model.tail(), &zero);
            let b = model.bounds_at(16, 0)?;
            assert!(!b.contains_zero());
            assert!(b.contains(D::new(s, 500)));
        }
    }
    assert_eq!(x.truncated_atan_on(1, &zero, 8)?.tail(), &zero);
    assert_eq!(x.truncated_atanh_on(1, &zero, 8)?.tail(), &zero);
    assert!(x.truncated_atan_on(65, &zero, 4097).is_ok());
    for (n, p) in [
        (i32::MAX as usize, 16),
        (1, 0),
        (4, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(x.atan_series_at(n, p), Err(RealError::Limit));
        assert_eq!(x.atanh_series_at(n, p), Err(RealError::Limit));
        assert_eq!(x.truncated_atan_on(n, &zero, p), Err(RealError::Limit));
        assert_eq!(x.truncated_atanh_on(n, &zero, p), Err(RealError::Limit));
    }
    Ok(())
}
