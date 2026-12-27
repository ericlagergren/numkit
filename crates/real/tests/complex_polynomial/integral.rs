//! Exact Gaussian antiderivatives and oriented segments.
use super::{Complex, D, Gaussian, P, Q, RealError, Test, check, point, rect, samples};

fn endpoint(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

fn g(x: i128, y: i128) -> Gaussian {
    Gaussian::new(Q::from_integer(x), Q::from_integer(y))
}

#[test]
fn every_degree_in_both_directions() -> Test {
    let a = endpoint(1, -2);
    let b = endpoint(-2, 3);
    let (u, v) = (g(1, -2), g(-2, 3));
    let mut left = u.clone();
    let mut right = v.clone();
    let mut terms = vec![point(2, -1)?];
    for degree in 0..=64 {
        let f = P::new(&terms)?;
        // Direct difference of exact antiderivative values.
        let delta = g(2, -1) * (&right - &left);
        let exact = delta.checked_div(&g(degree + 1, 0))?;
        let reverse = -&exact;
        for p in [1, 16, 55] {
            check(&f.integral_between(&a, &b, p)?, &exact)?;
            check(&f.integral_between(&b, &a, p)?, &reverse)?;
        }
        left *= &u;
        right *= &v;
        terms.push(point(0, 0)?);
    }
    Ok(())
}

#[test]
fn uncertain_coefficients_remain_fixed() -> Test {
    // Integral of az² + bz + c from 0 to 1+i.
    let a = rect("0", "0.25", "0", "0.125")?;
    let b = rect("0.5", "0.2", "-0.3", "0.5")?;
    let c = rect("-1", "0.3", "2", "0.25")?;
    let f = P::new(&[a.clone(), b.clone(), c.clone()])?;
    let a_points = samples(&a)?;
    let b_points = samples(&b)?;
    let c_points = samples(&c)?;
    let third = g(-2, 2).checked_div(&g(3, 0))?;
    for p in [1, 8, 32] {
        let value = f.integral_between(&endpoint(0, 0), &endpoint(1, 1), p)?;
        for a in &a_points {
            for b in &b_points {
                for c in &c_points {
                    let target = a * &third + b * g(0, 1) + c * g(1, 1);
                    check(&value, &target)?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn cancellation_and_short_segments() -> Test {
    let zero = point(0, 0)?;
    let mut terms = vec![zero.clone(); 64];
    terms[0] = point(2, -1)?;
    let f = P::new(&terms)?;
    let a = endpoint(-2, 3);
    let b = endpoint(2, -3);
    assert_eq!(f.integral_between(&a, &b, 5)?, zero);
    assert_eq!(f.integral_between(&a, &a, 5)?, zero);
    assert_eq!(P::new(&[])?.integral_between(&a, &b, 5)?, zero);

    // Subtract exact endpoints before any rounding of their common part.
    let left = Complex::new("1e40".parse()?, "-1e40".parse()?);
    let right = Complex::new(
        "10000000000000000000000000000000000000001".parse()?,
        "-10000000000000000000000000000000000000002".parse()?,
    );
    let constant = P::new(&[point(1, 0)?])?;
    assert_eq!(constant.integral_between(&left, &right, 2)?, point(1, -2)?);
    Ok(())
}

#[test]
fn invalid_coordinates_and_precision() -> Test {
    let empty = P::new(&[])?;
    let a = endpoint(1, 1);
    for bad in [D::NAN, D::INFINITY, -D::INFINITY] {
        let invalid = Complex::new(D::ZERO, bad);
        assert_eq!(
            empty.integral_between(&invalid, &a, 8),
            Err(RealError::Domain)
        );
        assert_eq!(
            empty.integral_between(&a, &invalid, 8),
            Err(RealError::Domain)
        );
    }
    for p in [0, 4097, usize::MAX] {
        assert_eq!(empty.integral_between(&a, &a, p), Err(RealError::Limit));
    }
    Ok(())
}
