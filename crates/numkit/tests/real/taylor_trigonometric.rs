//! Independent derivative cycles and Acb real-axis witnesses.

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

// Real components of sin(k + 0i) and cos(k + 0i).
fn acb(k: i32) -> Test<(Bounds, Bounds)> {
    let prefix = format!("{k} 0 ");
    let row = include_str!("complex_functions.txt")
        .lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .ok_or("missing point")?;
    let mut fields = row.split_whitespace().skip(4);
    let a = fields.next().ok_or("sin lo")?.parse()?;
    let b = fields.next().ok_or("sin hi")?.parse()?;
    let c = fields.nth(2).ok_or("cos lo")?.parse()?;
    let d = fields.next().ok_or("cos hi")?.parse()?;
    Ok((Bounds::new(a, b)?, Bounds::new(c, d)?))
}

fn check(s: &TaylorModel, c: &TaylorModel, t: i32, k: i32) -> Test {
    let point = Bounds::singleton(D::from(t))?;
    let (sin, cos) = acb(k)?;
    assert!(s.range_on(&point)?.encloses(sin));
    assert!(c.range_on(&point)?.encloses(cos));
    Ok(())
}

#[test]
fn all_origin_derivatives_and_analytic_tail() -> Test {
    for n in 1..=16 {
        let r = D::new(125, 3);
        let x = seed(-&r, r, n, 36)?;
        let (s, c) = x.sin_cos()?;
        for k in 0..=n {
            let factorial = D::from((1..=k as i128).product::<i128>());
            let (ds, dc) = [(0, 1), (1, 0), (0, -1), (-1, 0)][k % 4];
            for (model, expected) in [(&s, ds), (&c, dc)] {
                let (a, b) = model.coefficients()[k].as_bounds();
                let value = D::from(expected);
                assert!(a * &factorial <= value && b * &factorial >= value);
            }
        }
        // For a linear seed, substitution discards no powers through n.
        // The only remainder is bounded by (1/8)^(n+1)/(n+1)!.
        assert_eq!(s.remainder(), c.remainder());
        let (lo, hi) = s.remainder().as_bounds();
        assert!(lo < &D::ZERO && hi > &D::ZERO);
        assert_eq!(lo, &-hi);
        if n == 16 {
            assert!(hi > &D::new(1, 30) && hi < &D::new(2, 30));
        }
    }
    Ok(())
}

#[test]
fn acb_values_for_direct_and_nonlinear_inputs() -> Test {
    for p in [2, 24] {
        for n in [1, 2, 7, 16] {
            let y = seed(D::from(-2), D::from(2), n, p)?;
            let (s, c) = y.sin_cos()?;
            for k in -2..=2 {
                check(&s, &c, k, k)?;
            }
            let x = seed(-D::ONE, D::ONE, n, p)?;
            for sign in [-1, 1] {
                // At order one the entire quadratic term is a remainder.
                let a = [2 * sign, sign, -sign].map(D::from);
                let (s, c) = x.polynomial(&a)?.sin_cos()?;
                for t in -1..=1 {
                    check(&s, &c, t, sign * (2 * t * t + t - 1))?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn shared_input_cancellation_and_integral() -> Test {
    let r = D::new(125, 3);
    let x = seed(-&r, r, 8, 20)?;
    let (s, c) = x.sin_cos()?;
    let sin = x.sin()?;
    let cos = x.cos()?;
    for (a, b) in [(&s, &sin), (&c, &cos)] {
        assert_eq!(a.coefficients(), b.coefficients());
        assert_eq!(a.remainder(), b.remainder());
    }
    let (lo, hi) = s.sub(&x)?.range()?.into_bounds();
    assert!(lo > D::new(-4, 4) && hi < D::new(4, 4));
    let identity = s.mul(&s)?.add(&c.mul(&c)?)?;
    let (lo, hi) = identity.range()?.into_bounds();
    assert!(lo <= D::ONE && hi >= D::ONE);
    assert!(lo > D::new(99999, 5) && hi < D::new(100001, 5));

    let y = seed(-D::ONE, D::ONE, 16, 32)?;
    let (s, c) = y.sin_cos()?;
    assert!(s.integral()?.contains(D::ZERO));
    let integral = c.integral()?;
    let (a, b) = acb(1)?.0.into_bounds();
    assert!(integral.contains(D::from(2) * a));
    assert!(integral.contains(D::from(2) * b));
    Ok(())
}

#[test]
fn uncertain_constant_and_reduction_limit() -> Test {
    let x = seed(-D::ONE, D::ONE, 2, 1)?;
    let wide = x.constant(D::new(12, 1))?;
    assert_eq!(wide.coefficients()[0], Bounds::new(D::ONE, D::from(2))?);
    let (s, c) = wide.sin_cos()?;
    for k in [1, 2] {
        check(&s, &c, 0, k)?;
    }

    let z = seed(D::ZERO, D::ZERO, 1, 4096)?;
    let (s, c) = z.sin_cos()?;
    assert_eq!(s.range()?, Bounds::singleton(D::ZERO)?);
    assert_eq!(c.range()?, Bounds::singleton(D::ONE)?);

    let edge = D::from(1_i128 << 31);
    let a = seed(edge.clone(), edge.clone(), 4, 32)?;
    let value = a.sin()?.range()?;
    let mut fields = include_str!("reference-v1.txt")
        .lines()
        .find_map(|row| row.strip_prefix("sin_edge arb "))
        .ok_or("missing edge")?
        .split_whitespace();
    for _ in 0..2 {
        assert!(value.contains(fields.next().ok_or("bound")?.parse()?));
    }
    let too_big = a.constant(edge + D::ONE)?;
    assert!(matches!(too_big.sin_cos(), Err(RealError::Limit)));
    assert!(matches!(too_big.sin(), Err(RealError::Limit)));
    assert!(matches!(too_big.cos(), Err(RealError::Limit)));
    Ok(())
}
