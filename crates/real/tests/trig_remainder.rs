//! Rotation bounds checked against both components and their joint error.

use numkit::{Ball, Decimal as D};
use numkit_real::{BallPolynomial as Poly, Bounds, RealError};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn line() -> Test<Poly> {
    Ok(Poly::new(&[point(1)?, point(0)?])?)
}

#[test]
fn arb_values_and_joint_remainder() -> Test {
    // The constant interval [1,2] contains an interior sine maximum.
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
            let (s, c) = p.truncated_sin_cos_on(order, &domain, digits)?;
            let (sf, cf) = p.sin_cos_series_at(order, digits)?;
            assert_eq!(s.polynomial(), &sf);
            assert_eq!(c.polynomial(), &cf);
            assert_eq!(s.domain(), &domain);
            assert_eq!(s.tail(), c.tail());
            let (lower, upper) = s.tail().as_bounds();
            assert_eq!(lower, &-upper);
            let upper = upper.to_rational()?;
            let square = &upper * &upper;
            let s_range = s.bounds_at(32, 2)?;
            let c_range = c.bounds_at(32, 2)?;
            let mut checked = 0;
            for row in include_str!("trig_remainder.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                let i = cols.next().ok_or("sample")?.parse::<i128>()?;
                let tag = cols.next().ok_or("order")?;
                let lo = cols.next().ok_or("lower")?.parse()?;
                let hi = cols.next().ok_or("upper")?.parse::<D>()?;
                if tag == "sin" || tag == "cos" {
                    let x = Bounds::singleton(D::new(125 * i, 3))?;
                    let reference = Bounds::new(lo, hi)?;
                    let (model, range) = if tag == "sin" {
                        (&s, &s_range)
                    } else {
                        (&c, &c_range)
                    };
                    assert!(range.encloses(reference.clone()));
                    assert!(model.bounds_on(&x, 32, 0)?.encloses(reference));
                } else if tag.parse::<usize>()? == order {
                    // hi encloses the largest squared two-component error
                    // among the 16 corners at this x. Compare exactly.
                    assert!(hi.to_rational()? <= square);
                } else {
                    continue;
                }
                checked += 1;
            }
            assert_eq!(checked, 27);
        }
    }
    Ok(())
}

#[test]
fn norm_preservation_and_asymmetric_degrees() -> Test {
    let unit = Bounds::new(-D::ONE, D::ONE)?;
    let p = line()?;
    for (n, radius) in [(0, D::ONE), (1, D::new(5, 1)), (2, D::new(166667, 6))] {
        let (s, c) = p.truncated_sin_cos_on(n, &unit, 6)?;
        assert_eq!(s.tail(), c.tail());
        assert_eq!(s.tail().as_bounds().1, &radius);
    }
    // At order three the bound uses the rounded ball for −1/6.
    // It must round 1/24 outward and remain below 0.041667.
    let (s, c) = p.truncated_sin_cos_on(3, &unit, 6)?;
    assert_eq!(s.tail(), c.tail());
    let upper = s.tail().as_bounds().1;
    assert!(upper >= &D::new(416667, 7));
    assert!(upper < &D::new(41667, 6));

    let mut coeffs = vec![point(0)?; 65];
    coeffs[0] = point(1)?;
    let high = Poly::new(&coeffs)?;
    let (s, c) = high.truncated_sin_cos_on(63, &unit, 16)?;
    assert_eq!(s.tail(), &unit);
    assert_eq!(c.tail(), &unit);
    // P=x⁶⁴. S=x⁶⁴ and C=1. The only residual term is degree 127.
    let (s, c) = high.truncated_sin_cos_on(64, &unit, 16)?;
    assert_eq!(s.tail(), c.tail());
    assert_eq!(s.tail().as_bounds().1, &D::new(5, 1));
    Ok(())
}

#[test]
fn constants_and_limits() -> Test {
    let x = line()?;
    let zero = Bounds::singleton(D::ZERO)?;
    let huge = Bounds::new(D::ONE, D::new(1, -30))?;
    let (s, c) = x.truncated_sin_cos_on(0, &huge, 16)?;
    // Any two unit vectors have distance at most two.
    assert_eq!(s.tail().as_bounds().1, &D::from(2));
    assert_eq!(c.tail(), s.tail());
    assert_eq!(s.bounds_on(&zero, 8, 0), Err(RealError::Domain));
    let constant = Poly::new(&[Ball::new(D::ZERO, D::from(4))?])?;
    let (s, c) = constant.truncated_sin_cos_on(2, &huge, 8)?;
    assert_eq!(s.tail(), &zero);
    assert_eq!(c.tail(), &zero);
    assert!(!s.polynomial().coefficients()[0].is_singleton());
    assert_eq!(x.truncated_sin_cos_on(2, &zero, 16)?.0.tail(), &zero);
    for (n, p) in [(65, 16), (1, 0), (4, 4097), (usize::MAX, usize::MAX)] {
        assert_eq!(x.truncated_sin_cos_on(n, &zero, p), Err(RealError::Limit));
    }
    let too_large = Poly::new(&[Ball::new(D::new(1, -30), D::ZERO)?])?;
    assert_eq!(
        too_large.truncated_sin_cos_on(0, &zero, 16),
        Err(RealError::Limit)
    );
    Ok(())
}
