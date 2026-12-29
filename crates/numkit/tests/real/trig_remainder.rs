//! Circular and hyperbolic values checked together with their joint error.

use numkit::{
    Ball, Context, ConversionError, Decimal as D,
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
fn arb_values_and_joint_remainder() -> Test {
    check_pairs(include_str!("trig_remainder.txt"), false)
}

#[test]
fn arb_hyperbolic_values_and_joint_remainder() -> Test {
    check_pairs(include_str!("hyperbolic_remainder.txt"), true)
}

fn check_pairs(data: &str, hyperbolic: bool) -> Test {
    let (sine, cosine) = if hyperbolic {
        ("sinh", "cosh")
    } else {
        ("sin", "cos")
    };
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
            let ((s, c), (sf, cf)) = if hyperbolic {
                (
                    p.truncated_sinh_cosh_on(order, &domain, digits)?,
                    p.sinh_cosh_series_at(order, digits)?,
                )
            } else {
                (
                    p.truncated_sin_cos_on(order, &domain, digits)?,
                    p.sin_cos_series_at(order, digits)?,
                )
            };
            assert_eq!(s.polynomial(), &sf);
            assert_eq!(c.polynomial(), &cf);
            assert_eq!(s.domain(), &domain);
            assert_eq!(c.domain(), &domain);
            assert_eq!(s.tail(), c.tail());
            let (lower, upper) = s.tail().as_bounds();
            assert_eq!(lower, &-upper);
            let upper = upper.to_rational()?;
            let square = &upper * &upper;
            let s_range = s.bounds_at(32, 2)?;
            let c_range = c.bounds_at(32, 2)?;
            let mut checked = 0;
            for row in data.lines().filter(|r| !r.starts_with('#')) {
                let mut cols = row.split_whitespace();
                let i = cols.next().ok_or("sample")?.parse::<i128>()?;
                let tag = cols.next().ok_or("order")?;
                let lo = cols.next().ok_or("lower")?.parse()?;
                let hi = cols.next().ok_or("upper")?.parse::<D>()?;
                if tag == sine || tag == cosine {
                    let x = Bounds::singleton(D::new(125 * i, 3))?;
                    let reference = Bounds::new(lo, hi)?;
                    let (model, range) = if tag == sine {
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
fn hyperbolic_amplification_and_omitted_terms() -> Test {
    let domain = Bounds::new(D::new(75, 2), D::ONE)?;
    let p = Poly::new(&[point(1)?, point(4)?])?;
    // At x = 1 both changes from the order-zero prefix exceed 45
    // (sum positive differences in the scalar series through degree 11).
    // The joint error exceeds e^4. The bound uses both B₀ = e^4
    // and the amplification e, giving e^5.
    let (s, c) = p.truncated_sinh_cosh_on(0, &domain, 16)?;
    let bound = s.tail().as_bounds().1;
    assert_eq!(s.tail(), c.tail());
    assert!(*bound > D::new(1484, 1) && *bound < D::new(1485, 1));
    let outside = Bounds::singleton(D::ZERO)?;
    assert_eq!(s.bounds_on(&outside, 8, 0), Err(RealError::Domain));
    assert_eq!(c.bounds_on(&outside, 8, 0), Err(RealError::Domain));

    let mut terms = vec![point(0)?; 65];
    terms[0] = point(-1)?;
    let high = Poly::new(&terms)?;
    // P = −x^64 contributes even if no nonconstant term is retained.
    let (s, c) = high.truncated_sinh_cosh_on(63, &domain, 16)?;
    assert!(s.polynomial().coefficients().is_empty());
    assert_eq!(c.polynomial().coefficients(), &[point(1)?]);
    assert_eq!(s.tail(), c.tail());
    let bound = s.tail().as_bounds().1;
    assert!(*bound > D::new(271, 2) && *bound < D::new(272, 2));
    let (s, c) = high.truncated_sinh_cosh_on(64, &domain, 16)?;
    assert_eq!(s.polynomial(), &high);
    assert_eq!(c.polynomial().coefficients(), &[point(1)?]);
    assert_eq!(s.tail(), c.tail());
    let bound = s.tail().as_bounds().1;
    assert!(*bound > D::new(135, 2) && *bound < D::new(136, 2));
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
    let (s, c) = constant.truncated_sinh_cosh_on(2, &huge, 8)?;
    assert_eq!(s.tail(), &zero);
    assert_eq!(c.tail(), &zero);
    assert!(!s.polynomial().coefficients()[0].is_singleton());
    assert_eq!(x.truncated_sinh_cosh_on(2, &zero, 16)?.0.tail(), &zero);
    assert_eq!(
        x.truncated_sinh_cosh_on(0, &huge, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    assert!(x.truncated_sin_cos_on(65, &zero, 4097).is_ok());
    for (n, p) in [
        (i32::MAX as usize, 16),
        (1, 0),
        (4, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(x.truncated_sin_cos_on(n, &zero, p), Err(RealError::Limit));
        assert_eq!(x.truncated_sinh_cosh_on(n, &zero, p), Err(RealError::Limit));
    }
    let too_large = Poly::new(&[Ball::new(D::new(1, -30), D::ZERO)?])?;
    assert_eq!(
        too_large.truncated_sinh_cosh_on(0, &zero, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    assert!(too_large.truncated_sin_cos_on(0, &zero, 16).is_ok());
    Ok(())
}
