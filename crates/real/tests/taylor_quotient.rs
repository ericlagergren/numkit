//! Exact quotient witnesses for Taylor models.

use numkit::Decimal as D;
use numkit_real::{Bounds, RealError, RealSet, TaylorModel};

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
