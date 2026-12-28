//! Independent half-power coefficients, signed residuals and path checks.
use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{BallPolynomial as Poly, Bounds, RealError};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

#[test]
fn arb_coefficient_value_and_residual_bounds() -> Test {
    let p = Poly::new(&[
        Ball::new(D::ZERO, D::new(625, 4))?,
        point(0)?,
        point(0)?,
        Ball::new(D::ZERO, D::new(25, 2))?,
        Ball::new(D::ZERO, D::new(5, 1))?,
        Ball::new(D::new(15, 1), D::new(5, 1))?,
    ])?;
    let domain = Bounds::new(-D::ONE, D::new(75, 2))?;
    for digits in [1, 12, 50] {
        for order in [0, 2, 5, 8] {
            let s = p.truncated_sqrt_on(order, &domain, digits)?;
            let r = p.truncated_recip_sqrt_on(order, &domain, digits)?;
            assert_eq!(s.polynomial(), &p.sqrt_series_at(order, digits)?);
            assert_eq!(r.polynomial(), &p.recip_sqrt_series_at(order, digits)?);
            assert_eq!(s.domain(), &domain);
            assert_eq!(r.domain(), &domain);
            let mut checked = 0;
            for row in include_str!("root_series.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                let model = match cols.next() {
                    Some("sqrt") => &s,
                    Some("rsqrt") => &r,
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
fn signed_residual_at_degree_128() -> Test {
    // P = 1 − x^64/2. The path from 0 to 1 has range [1/2, 1].
    let mut terms = vec![point(0)?; 65];
    terms[0] = Ball::new(D::new(-5, 1), D::ZERO)?;
    terms[64] = point(1)?;
    let p = Poly::new(&terms)?;
    let x = Bounds::singleton(D::ONE)?;
    let s = p.truncated_sqrt_on(63, &x, 18)?;
    let r = p.truncated_recip_sqrt_on(63, &x, 18)?;
    assert_eq!(s.polynomial().coefficients(), &[point(1)?]);
    assert_eq!(r.polynomial(), s.polynomial());
    assert!(s.tail().as_bounds().1 < &D::ZERO);
    assert_eq!(r.tail(), &Bounds::new(D::new(25, 2), D::new(5, 1))?);
    // Only x^128 remains, with weights −1/32 and 3/32 respectively.
    let s = p.truncated_sqrt_on(64, &x, 18)?;
    let r = p.truncated_recip_sqrt_on(64, &x, 18)?;
    let (a, b) = s.tail().as_bounds();
    assert!(*a < D::new(-8838, 5) && *a > D::new(-8840, 5));
    assert!(*b < D::new(-2209, 5) && *b > D::new(-2210, 5));
    assert_eq!(r.tail(), &Bounds::new(D::new(9375, 5), D::new(1875, 4))?);
    assert_eq!(
        s.bounds_on(&Bounds::singleton(D::ZERO)?, 18, 0),
        Err(RealError::Domain)
    );
    Ok(())
}

#[test]
fn exact_square_and_negative_prefixes() -> Test {
    // sqrt((1+x)^2) = 1+x on the positive branch.
    let p = Poly::new(&[point(1)?, point(2)?, point(1)?])?;
    let domain = Bounds::new(D::ZERO, D::from(3))?;
    let s = p.truncated_sqrt_on(1, &domain, 18)?;
    assert_eq!(s.polynomial().coefficients(), &[point(1)?, point(1)?]);
    assert_eq!(s.tail(), &Bounds::singleton(D::ZERO)?);
    let r = p.recip_sqrt_series_at(64, 18)?;
    assert_eq!(r.coefficients().len(), 65);
    for (n, c) in r.coefficients().iter().rev().enumerate() {
        assert_eq!(c, &point(if n % 2 == 0 { 1 } else { -1 })?);
    }
    // The singularity at −1/4 puts x = 1 outside the Taylor disk.
    // Both retained polynomials are negative at 1.
    let p = Poly::new(&[point(4)?, point(1)?])?;
    let x = Bounds::singleton(D::ONE)?;
    let s = p.truncated_sqrt_on(4, &x, 24)?;
    let r = p.truncated_recip_sqrt_on(1, &x, 24)?;
    assert_eq!(
        s.polynomial().coefficients(),
        &[point(-10)?, point(4)?, point(-2)?, point(2)?, point(1)?]
    );
    assert_eq!(r.polynomial().coefficients(), &[point(-2)?, point(1)?]);
    assert!(
        s.tail()
            .encloses(Bounds::new(D::new(7236, 3), D::new(7237, 3))?)
    );
    assert!(
        r.tail()
            .encloses(Bounds::new(D::new(1447, 3), D::new(1448, 3))?)
    );
    Ok(())
}

#[test]
fn strict_positive_domain_and_work_limits() -> Test {
    let d = Bounds::new(D::ONE, D::from(2))?;
    for p in [
        Poly::new(&[])?,
        Poly::new(&[point(1)?, point(0)?])?,
        Poly::new(&[point(-1)?])?,
    ] {
        assert_eq!(p.sqrt_series_at(0, 16), Err(RealError::Domain));
        assert_eq!(p.recip_sqrt_series_at(0, 16), Err(RealError::Domain));
        assert_eq!(p.truncated_sqrt_on(2, &d, 16), Err(RealError::Domain));
        assert_eq!(p.truncated_recip_sqrt_on(2, &d, 16), Err(RealError::Domain));
    }
    let mixed = Poly::new(&[Ball::new(D::ONE, D::ONE)?])?;
    assert_eq!(mixed.sqrt_series_at(0, 8), Err(RealError::Unresolved));
    assert_eq!(mixed.recip_sqrt_series_at(2, 8), Err(RealError::Unresolved));
    // (2x−1)² touches zero on the way to the strictly positive domain.
    let crossing = Poly::new(&[point(4)?, point(-4)?, point(1)?])?;
    for p in [mixed, crossing] {
        assert_eq!(p.truncated_sqrt_on(1, &d, 16), Err(RealError::Unresolved));
        assert_eq!(
            p.truncated_recip_sqrt_on(1, &d, 16),
            Err(RealError::Unresolved)
        );
    }
    let constant = Poly::new(&[Ball::new(D::from(2), D::ONE)?])?;
    let zero = Bounds::singleton(D::ZERO)?;
    let line = Poly::new(&[point(-1)?, point(1)?])?;
    for m in [
        constant.truncated_sqrt_on(2, &d, 8)?,
        constant.truncated_recip_sqrt_on(2, &d, 8)?,
        line.truncated_sqrt_on(3, &zero, 16)?,
        line.truncated_recip_sqrt_on(3, &zero, 16)?,
    ] {
        assert_eq!(m.tail(), &zero);
    }
    assert_eq!(line.sqrt_series_at(0, 4096)?.coefficients(), &[point(1)?]);
    for (n, t) in [(65, 16), (usize::MAX, 1), (0, 0), (0, 4097)] {
        assert_eq!(constant.sqrt_series_at(n, t), Err(RealError::Limit));
        assert_eq!(constant.recip_sqrt_series_at(n, t), Err(RealError::Limit));
        assert_eq!(
            constant.truncated_sqrt_on(n, &zero, t),
            Err(RealError::Limit)
        );
        assert_eq!(
            constant.truncated_recip_sqrt_on(n, &zero, t),
            Err(RealError::Limit)
        );
    }
    Ok(())
}

#[test]
fn normalize_a_common_scale_before_the_recurrence() -> Test {
    // Multiplying a coefficient by the initial root before dividing
    // by the constant would exceed the exponent budget at these scales.
    for e in [MAX_EXPONENT - 1, 1 - MAX_EXPONENT] {
        let a = Ball::new(D::from_parts(false, 1u8.into(), e)?, D::ZERO)?;
        let p = Poly::new(&[a.clone(), a])?;
        let domain = Bounds::new(D::ZERO, D::ONE)?;
        let s = p.truncated_sqrt_on(2, &domain, 18)?;
        let r = p.truncated_recip_sqrt_on(2, &domain, 18)?;
        for (m, exponent) in [(s, e / 2), (r, -e / 2)] {
            let initial = D::from_parts(false, 1u8.into(), exponent)?;
            assert_eq!(
                m.polynomial().coefficients().last(),
                Some(&Ball::new(initial, D::ZERO)?)
            );
            assert_ne!(m.tail(), &Bounds::singleton(D::ZERO)?);
        }
    }
    Ok(())
}
