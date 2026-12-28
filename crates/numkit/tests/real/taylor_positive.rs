//! Independent rational logarithms and square-root inequalities.

use numkit::{
    Decimal as D, Rational as Q,
    real::{Bounds, RealError, RealSet, TaylorModel},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn seed(a: D, b: D, n: usize, p: usize) -> Test<TaylorModel> {
    Ok(RealSet::from(Bounds::new(a, b)?)
        .taylor(n, p)?
        .ok_or(RealError::Domain)?)
}

// For 1/2 ≤ y ≤ 3, t = (y−1)/(y+1) has magnitude at most 1/2.
// After 48 terms of 2 atanh(t) the omitted sum is below 3 |t|^97.
fn check_log(value: Bounds, y: &D) -> Test {
    let y = y.to_rational()?;
    let t = (&y - Q::ONE).checked_div(&(&y + Q::ONE))?;
    let square = &t * &t;
    let mut power = t;
    let mut sum = Q::ZERO;
    for k in 0..48 {
        sum += power.checked_div(&Q::from_integer(2 * k + 1))?;
        power *= &square;
    }
    sum *= Q::from_integer(2);
    let mut error = power * Q::from_integer(3);
    if error < Q::ZERO {
        error = -error;
    }
    let (a, b) = value.as_bounds();
    assert!(a.to_rational()? <= &sum - &error);
    assert!(b.to_rational()? >= &sum + &error);
    Ok(())
}

fn check_root(value: Bounds, y: &D) {
    let (a, b) = value.as_bounds();
    assert!(a <= &D::ZERO || a * a <= *y);
    assert!(b >= &D::ZERO && b * b >= *y);
}

#[test]
fn linear_and_quadratic_grid_with_remainders() -> Test {
    for n in [1, 2, 5, 16] {
        for p in [2, 20] {
            let x = seed(D::new(-5, 1), D::new(5, 1), n, p)?;
            let linear = x.add(&x.constant(D::ONE)?)?;
            let square = x.polynomial(&[D::from(8), D::ZERO, D::ONE])?;
            for (i, y) in [linear, square].into_iter().enumerate() {
                let log = y.ln()?;
                let root = y.sqrt()?;
                for j in -10..=10 {
                    let t = D::new(5 * j, 2);
                    let exact = if i == 0 {
                        D::ONE + &t
                    } else {
                        D::ONE + D::from(8) * &t * &t
                    };
                    let point = Bounds::singleton(t)?;
                    check_log(log.range_on(&point)?, &exact)?;
                    check_root(root.range_on(&point)?, &exact);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn derivatives_signed_remainders_and_cancellation() -> Test {
    let r = D::new(125, 3);
    let x = seed(-&r, r, 16, 40)?;
    let y = x.add(&x.constant(D::ONE)?)?;
    let log = y.ln()?;
    let root = y.sqrt()?;
    let mut binomial = Q::ONE;
    for k in 1..=16_i128 {
        binomial *= Q::from_integer(3 - 2 * k);
        binomial = binomial.checked_div(&Q::from_integer(2 * k))?;
        let sign = if k % 2 == 1 { 1 } else { -1 };
        let weight = Q::from_integer(sign).checked_div(&Q::from_integer(k))?;
        for (model, expected) in [(&log, &weight), (&root, &binomial)] {
            let (lo, hi) = model.coefficients()[k as usize].as_bounds();
            assert!(&lo.to_rational()? <= expected && expected <= &hi.to_rational()?);
        }
    }
    let residual = root.mul(&root)?.sub(&y)?;
    let (lo, hi) = residual.range()?.into_bounds();
    assert!(lo <= D::ZERO && hi >= D::ZERO);
    assert!(lo > D::new(-1, 14) && hi < D::new(1, 14));

    let x = seed(D::new(-25, 2), D::new(25, 2), 1, 24)?;
    let y = x.add(&x.constant(D::ONE)?)?;
    for model in [y.ln()?, y.sqrt()?] {
        let (a, b) = model.remainder().as_bounds();
        assert!(a < &D::ZERO && b.is_zero());
    }
    assert_eq!(y.ln()?.sub(&x)?.range()?.as_bounds().1, &D::ZERO);
    Ok(())
}

#[test]
fn zero_boundary_and_domain_failures() -> Test {
    let y = seed(D::ZERO, D::from(4), 4, 16)?;
    let root = y.sqrt()?;
    let zero = Bounds::singleton(D::ZERO)?;
    assert!(root.coefficients().iter().all(|c| c == &zero));
    assert_eq!(root.remainder(), &Bounds::new(D::ZERO, D::from(2))?);
    assert_eq!(root.integral()?, Bounds::new(D::ZERO, D::from(8))?);
    assert!(matches!(y.ln(), Err(RealError::Unresolved)));
    let z = seed(D::ZERO, D::ZERO, 1, 4096)?;
    assert_eq!(z.sqrt()?.range()?, zero);
    assert!(matches!(z.ln(), Err(RealError::Domain)));
    let negative = seed(D::from(-2), -D::ONE, 1, 12)?;
    assert!(matches!(negative.ln(), Err(RealError::Domain)));
    assert!(matches!(negative.sqrt(), Err(RealError::Domain)));
    let touching = seed(-D::ONE, D::ZERO, 1, 12)?;
    assert!(matches!(touching.ln(), Err(RealError::Domain)));
    assert!(matches!(touching.sqrt(), Err(RealError::Unresolved)));
    let mixed = seed(-D::ONE, D::ONE, 2, 16)?;
    assert!(matches!(mixed.ln(), Err(RealError::Unresolved)));
    assert!(matches!(mixed.sqrt(), Err(RealError::Unresolved)));
    let abs = mixed.mul(&mixed)?.sqrt()?;
    assert_eq!(abs.remainder(), &Bounds::new(D::ZERO, D::ONE)?);
    assert!(abs.integral()?.contains(D::ONE));
    Ok(())
}

#[test]
fn singleton_values_against_arb() -> Test {
    let a = D::ONE + D::new(1, 24);
    let log = seed(a.clone(), a, 4, 40)?.ln()?;
    let root = seed(D::from(2), D::from(2), 4, 40)?.sqrt()?;
    for (name, model) in [("ln_near_one", log), ("root", root)] {
        let prefix = format!("{name} arb ");
        let row = include_str!("reference-v1.txt")
            .lines()
            .find_map(|line| line.strip_prefix(prefix.as_str()))
            .ok_or("missing fixture")?;
        let mut fields = row.split_whitespace();
        let a = fields.next().ok_or("lower")?.parse()?;
        let b = fields.next().ok_or("upper")?.parse()?;
        assert!(model.range()?.encloses(Bounds::new(a, b)?));
    }
    Ok(())
}
