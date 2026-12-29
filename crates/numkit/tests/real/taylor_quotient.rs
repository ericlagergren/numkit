//! Exact quotient witnesses for Taylor models.

use numkit::{
    Decimal as D,
    real::{Bounds, RealError, RealSet, TaylorModel},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn seed(a: D, b: D, n: usize, p: usize) -> Result<TaylorModel, RealError> {
    RealSet::from(Bounds::new(a, b)?)
        .taylor(n, p)?
        .ok_or(RealError::Domain)
}

// Cross-multiply exactly, so the oracle never divides or rounds.
fn check(value: Bounds, numerator: &D, denominator: &D) {
    let (a, b) = value.as_bounds();
    let x = a * denominator;
    let y = b * denominator;
    if denominator > &D::ZERO {
        assert!(&x <= numerator && numerator <= &y);
    } else {
        assert!(&y <= numerator && numerator <= &x);
    }
}

#[test]
fn signed_geometric_tail_and_coefficients() -> Test {
    let x = seed(-D::ONE, D::ONE, 1, 16)?;
    for sign in [1_i128, -1] {
        let y = x.add(&x.constant(D::from(2 * sign))?)?;
        let inverse = y.recip()?;
        let constant = D::new(5 * sign, 1);
        let slope = D::new(-25, 2);
        assert_eq!(inverse.coefficients()[0], Bounds::singleton(constant)?);
        assert_eq!(inverse.coefficients()[1], Bounds::singleton(slope)?);
        let quarter = D::new(25, 2);
        let tail = if sign > 0 {
            Bounds::new(D::ZERO, quarter)?
        } else {
            Bounds::new(-quarter, D::ZERO)?
        };
        assert_eq!(inverse.remainder(), &tail);
    }
    Ok(())
}

#[test]
fn finite_identity_even_outside_geometric_convergence() -> Test {
    let x = seed(-D::ONE, D::ONE, 2, 24)?;
    for a in [1_i128, 2] {
        // Y = 1 + a x², with |D| equal to a at either endpoint.
        let y = x.polynomial(&[D::from(a), D::ZERO, D::ONE])?;
        let inverse = y.recip()?;
        // The square of D contributes [0,a²] after truncation.
        // D³/Y contributes [−a³,0] by interval evaluation.
        let tail = Bounds::new(D::from(-a * a * a), D::from(a * a))?;
        assert_eq!(inverse.remainder(), &tail);
        for t in [-D::ONE, D::ONE] {
            let image = inverse.range_on(&Bounds::singleton(t)?)?;
            check(image, &D::ONE, &D::from(1 + a));
        }
    }
    Ok(())
}

#[test]
fn exact_grid_with_both_signs_and_input_remainders() -> Test {
    for n in [1, 2, 5, 16] {
        for p in [1, 4, 20] {
            let x = seed(D::new(-5, 1), D::new(5, 1), n, p)?;
            let top = x.polynomial(&[D::from(3), -D::ONE, D::ONE])?;
            for sign in [1, -1] {
                for (a, b, c) in [(0, 1, 2), (4, 0, 1), (8, 0, 1)] {
                    let coeffs = [a * sign, b * sign, c * sign].map(D::from);
                    let y = x.polynomial(&coeffs)?;
                    let inverse = y.recip()?;
                    let quotient = top.div(&y)?;
                    for i in -10..=10 {
                        let t = D::new(i * 5, 2);
                        let u = (D::from(3) * &t - D::ONE) * &t + D::ONE;
                        let v = (&coeffs[0] * &t + &coeffs[1]) * &t + &coeffs[2];
                        let point = Bounds::singleton(t)?;
                        check(inverse.range_on(&point)?, &D::ONE, &v);
                        check(quotient.range_on(&point)?, &u, &v);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn shared_input_cancellation_stays_narrow() -> Test {
    let r = D::new(125, 3);
    let x = seed(-&r, r, 16, 30)?;
    for sign in [1, -1] {
        let y = x.add(&x.constant(D::from(sign))?)?;
        let one = x.constant(D::ONE)?;
        let z = y.div(&y)?.sub(&one)?;
        let (lo, hi) = z.range()?.into_bounds();
        assert!(lo < D::ZERO && hi > D::ZERO);
        assert!(lo > D::new(-2, 15) && hi < D::new(2, 15));
        assert!(z.integral()?.contains(D::ZERO));
    }
    Ok(())
}

#[test]
fn distinguish_zero_overlap_and_independent_seeds() -> Test {
    let x = seed(-D::ONE, D::ONE, 1, 12)?;
    let zero = x.constant(D::ZERO)?;
    assert!(matches!(zero.recip(), Err(RealError::Domain)));
    assert!(matches!(zero.div(&zero), Err(RealError::Domain)));
    let touch = x.add(&x.constant(D::ONE)?)?;
    for y in [x.clone(), touch, x.mul(&x)?] {
        assert!(matches!(y.recip(), Err(RealError::Unresolved)));
        assert!(matches!(zero.div(&y), Err(RealError::Unresolved)));
    }
    let other = seed(-D::ONE, D::ONE, 1, 12)?.constant(D::ONE)?;
    assert!(matches!(x.div(&other), Err(RealError::Domain)));
    let two = seed(D::from(2), D::from(2), 1, 4096)?;
    assert_eq!(two.recip()?.range()?, Bounds::singleton(D::new(5, 1))?);
    Ok(())
}

#[test]
fn power_grid_uses_exact_integer_products() -> Test {
    for n in [1, 2, 4, 16] {
        for p in [2, 20] {
            let x = seed(D::new(-5, 1), D::new(5, 1), n, p)?;
            for sign in [1, -1] {
                let coefficients = [sign, 2 * sign].map(D::from);
                let y = x.polynomial(&coefficients)?;
                for exponent in [-9_i32, -4, -1, 0, 1, 3, 8, 11] {
                    let z = y.powi(exponent)?;
                    for i in -10..=10 {
                        let t = D::new(i * 5, 2);
                        let a = &coefficients[0] * &t + &coefficients[1];
                        let magnitude = exponent.unsigned_abs();
                        let power = (0..magnitude).fold(D::ONE, |v, _| v * &a);
                        let value = z.range_on(&Bounds::singleton(t)?)?;
                        if exponent < 0 {
                            check(value, &D::ONE, &power);
                        } else {
                            assert!(value.contains(power));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn power_shift_and_full_i32_range() -> Test {
    let r = D::new(1, 12);
    let x = seed(-&r, r, 2, 45)?;
    let y = x.add(&x.constant(D::from(2))?)?;
    let z = y.powi(100)?;
    // The shift affects all low coefficients even with a large exponent.
    let low = [1_i128 << 100, 100_i128 << 99, 4950_i128 << 98];
    for (c, value) in z.coefficients().iter().zip(low) {
        assert_eq!(c, &Bounds::singleton(D::from(value))?);
    }
    assert!(!z.remainder().is_singleton());

    let y = x.add(&x.constant(D::ONE)?)?;
    for exponent in [i32::MIN, i32::MIN + 1, i32::MAX] {
        let z = y.powi(exponent)?;
        let e = i128::from(exponent);
        for (c, value) in z.coefficients().iter().zip([1, e, e * (e - 1) / 2]) {
            assert_eq!(c, &Bounds::singleton(D::from(value))?);
        }
        assert!(z.range_on(&Bounds::singleton(D::ZERO)?)?.contains(D::ONE));
        // All these true values are close to one on the tiny domain.
        let (a, b) = z.range()?.into_bounds();
        assert!(a > D::new(99, 2) && b < D::new(101, 2));
    }
    Ok(())
}

#[test]
fn power_zero_crossing_and_signed_extremes() -> Test {
    let x = seed(-D::ONE, D::ONE, 2, 16)?;
    let zero = x.constant(D::ZERO)?;
    let one = x.constant(D::ONE)?;
    let point = Bounds::singleton(D::ZERO)?;
    assert_eq!(zero.powi(0)?.sub(&one)?.range()?, point);
    assert_eq!(x.powi(0)?.sub(&one)?.range()?, point);
    assert_eq!(x.powi(1)?.sub(&x)?.range()?, point);
    assert_eq!(zero.powi(i32::MAX)?.range()?, point);
    assert_eq!(x.powi(2)?.range()?, Bounds::new(D::ZERO, D::ONE)?);
    assert_eq!(x.powi(3)?.range()?, *x.domain());
    for e in [-1, -2, i32::MIN] {
        assert!(matches!(zero.powi(e), Err(RealError::Domain)));
        assert!(matches!(x.powi(e), Err(RealError::Unresolved)));
        let touch = x.add(&one)?;
        assert!(matches!(touch.powi(e), Err(RealError::Unresolved)));
    }
    let minus = x.constant(-D::ONE)?;
    for e in [i32::MAX, i32::MIN + 1] {
        assert_eq!(minus.powi(e)?.range()?, Bounds::singleton(-D::ONE)?);
    }
    assert_eq!(minus.powi(i32::MIN)?.range()?, Bounds::singleton(D::ONE)?);
    Ok(())
}

#[test]
fn power_input_remainder_and_shared_cancellation() -> Test {
    let x = seed(-D::ONE, D::ONE, 1, 16)?;
    let square = x.mul(&x)?;
    // This input consists entirely of a remainder in [0, 1].
    assert_eq!(square.powi(4)?.range()?, Bounds::new(D::ZERO, D::ONE)?);
    let r = D::new(125, 3);
    let x = seed(-&r, r, 16, 36)?;
    let y = x.add(&x.constant(D::ONE)?)?;
    let identity = y.powi(-2)?.mul(&y.powi(2)?)?;
    let residual = identity.sub(&x.constant(D::ONE)?)?;
    let (a, b) = residual.range()?.into_bounds();
    assert!(a <= D::ZERO && b >= D::ZERO);
    assert!(a > D::new(-1, 12) && b < D::new(1, 12));
    Ok(())
}
