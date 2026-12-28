//! Hyperbolic Taylor models against derivative cycles and imaginary-axis Acb values.

use numkit::{
    Decimal as D,
    real::{Bounds, RealError, RealSet, TaylorModel},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn seed(a: D, b: D, n: usize, p: usize) -> Test<TaylorModel> {
    Ok(RealSet::from(Bounds::new(a, b)?)
        .taylor(n, p)?
        .ok_or(RealError::Domain)?)
}

// sin(ik) = i sinh(k), cos(ik) = cosh(k).
fn acb(k: i32) -> Test<(Bounds, Bounds)> {
    let prefix = format!("0 {k} ");
    let row = include_str!("complex_functions.txt")
        .lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .ok_or("missing point")?;
    let mut fields = row.split_whitespace().skip(6);
    let a = fields.next().ok_or("sinh lo")?.parse()?;
    let b = fields.next().ok_or("sinh hi")?.parse()?;
    let c = fields.next().ok_or("cosh lo")?.parse()?;
    let d = fields.next().ok_or("cosh hi")?.parse()?;
    Ok((Bounds::new(a, b)?, Bounds::new(c, d)?))
}

#[test]
fn direct_and_nonlinear_acb_checks() -> Test {
    for n in [1, 2, 7, 16] {
        for p in [2, 24] {
            let x = seed(D::from(-2), D::from(2), n, p)?;
            let (s, c) = x.sinh_cosh()?;
            for k in -2..=2 {
                let t = Bounds::singleton(D::from(k))?;
                let (a, b) = acb(k)?;
                assert!(s.range_on(&t)?.encloses(a));
                assert!(c.range_on(&t)?.encloses(b));
            }
            // The quadratic term is entirely in the remainder at order 1.
            let y = seed(-D::ONE, D::ONE, n, p)?;
            for sign in [1, -1] {
                let coeffs = [2 * sign, sign, -sign].map(D::from);
                let (s, c) = y.polynomial(&coeffs)?.sinh_cosh()?;
                for k in -1..=1 {
                    let t = Bounds::singleton(D::from(k))?;
                    let (a, b) = acb(sign * (2 * k * k + k - 1))?;
                    assert!(s.range_on(&t)?.encloses(a));
                    assert!(c.range_on(&t)?.encloses(b));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn all_origin_coefficients_and_signed_remainders() -> Test {
    for n in 1..=16 {
        let r = D::new(125, 3);
        let x = seed(-&r, r, n, 36)?;
        let (s, c) = x.sinh_cosh()?;
        for k in 0..=n {
            let factorial = D::from((1..=k as i128).product::<i128>());
            let (one, zero) = if k % 2 == 0 { (&c, &s) } else { (&s, &c) };
            let (lo, hi) = one.coefficients()[k].as_bounds();
            assert!(lo * &factorial <= D::ONE && hi * &factorial >= D::ONE);
            assert_eq!(zero.coefficients()[k], Bounds::singleton(D::ZERO)?);
        }
        // The first omitted term has even power when n is odd.
        if n % 2 == 1 {
            let (lo, hi) = c.remainder().as_bounds();
            assert!(lo.is_zero() && hi > &D::ZERO);
        }
        if n == 16 {
            // At degree 17 the derivative of sinh is cosh, and vice versa.
            let sr = s.remainder().as_bounds().1;
            let cr = c.remainder().as_bounds().1;
            assert!(sr > &D::new(1, 30) && sr < &D::new(2, 30));
            assert!(cr > &D::new(1, 31) && cr < &D::new(2, 31));
        }
    }
    Ok(())
}

#[test]
fn paired_wrappers_cancellation_and_integration() -> Test {
    let r = D::new(125, 3);
    let x = seed(-&r, r, 8, 20)?;
    let (s, c) = x.sinh_cosh()?;
    for (model, alone) in [(&s, x.sinh()?), (&c, x.cosh()?)] {
        assert_eq!(model.coefficients(), alone.coefficients());
        assert_eq!(model.remainder(), alone.remainder());
    }
    let (lo, hi) = s.sub(&x)?.range()?.into_bounds();
    assert!(lo > D::new(-4, 4) && hi < D::new(4, 4));
    let identity = c.mul(&c)?.sub(&s.mul(&s)?)?;
    let (lo, hi) = identity.range()?.into_bounds();
    assert!(lo <= D::ONE && hi >= D::ONE);
    assert!(lo > D::new(99999, 5) && hi < D::new(100001, 5));

    let y = seed(-D::ONE, D::ONE, 16, 32)?;
    let (s, c) = y.sinh_cosh()?;
    assert!(s.integral()?.contains(D::ZERO));
    let integral = c.integral()?;
    let (a, b) = acb(1)?.0.into_bounds();
    assert!(integral.contains(D::from(2) * a));
    assert!(integral.contains(D::from(2) * b));
    Ok(())
}

#[test]
fn singleton_precision_and_derivative_reduction_limits() -> Test {
    let z = seed(D::ZERO, D::ZERO, 1, 4096)?;
    let (s, c) = z.sinh_cosh()?;
    assert_eq!(s.range()?, Bounds::singleton(D::ZERO)?);
    assert_eq!(c.range()?, Bounds::singleton(D::ONE)?);
    let r = D::new(1, 12);
    let value = seed(r.clone(), r, 4, 48)?.cosh()?.range()?;
    let mut fields = include_str!("reference-v1.txt")
        .lines()
        .find_map(|line| line.strip_prefix("cosh_small arb "))
        .ok_or("missing reference")?
        .split_whitespace();
    for _ in 0..2 {
        assert!(value.contains(fields.next().ok_or("bound")?.parse()?));
    }
    // Center reduction succeeds at zero, but the derivative hull is too wide.
    let edge = D::from(1_i128 << 31) + D::ONE;
    let wide = seed(-&edge, edge, 2, 24)?;
    assert!(matches!(wide.sinh_cosh(), Err(RealError::Limit)));
    assert!(matches!(wide.sinh(), Err(RealError::Limit)));
    assert!(matches!(wide.cosh(), Err(RealError::Limit)));
    Ok(())
}
