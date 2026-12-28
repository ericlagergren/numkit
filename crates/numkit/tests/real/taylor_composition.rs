//! Explicit substitution between independent Taylor model domains.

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

#[test]
fn recenter_and_retain_the_inner_axis() -> Test {
    let x = seed(-D::ONE, D::ONE, 4, 20)?;
    let inner = x.mul(&x)?.add(&x.constant(D::from(3))?)?;
    let y = seed(D::from(2), D::from(8), 2, 12)?;
    let z = y.mul(&y)?.compose(&inner)?;
    assert_eq!(z.center(), x.center());
    assert_eq!(z.domain(), x.domain());
    let zero = Bounds::singleton(D::ZERO)?;
    assert_eq!(z.remainder(), &zero);
    // y is centered at 5, inner at the value 3. Recover (3 + x²)².
    assert_eq!(z.coefficients().len(), 5);
    for (coefficient, c) in z.coefficients().iter().zip([9, 0, 6, 0, 1]) {
        assert_eq!(coefficient, &Bounds::singleton(D::from(c))?);
    }
    assert_eq!(z.range()?, Bounds::new(D::from(9), D::from(16))?);
    let half = Bounds::new(D::new(5, 1), D::ONE)?;
    let expected = Bounds::new(D::new(105625, 4), D::from(16))?;
    assert_eq!(z.range_on(&half)?, expected);
    assert!(z.integral()?.contains(D::new(224, 1)));
    assert_eq!(z.sub(&inner.mul(&inner)?)?.range()?, zero);
    assert_eq!(z.add(&x)?.sub(&z)?.range()?, x.range()?);
    assert!(matches!(z.add(&y), Err(RealError::Domain)));

    // Equal domains do not make distinct inputs interchangeable in a sum.
    let other = seed(-D::ONE, D::ONE, 2, 16)?;
    assert!(matches!(other.add(&x), Err(RealError::Domain)));
    let identity = other.compose(&x)?;
    assert_eq!(identity.sub(&x)?.range()?, zero);
    assert_eq!(x.compose(&x)?.sub(&x)?.range()?, zero);
    Ok(())
}

#[test]
fn every_outer_power_contributes_before_truncation() -> Test {
    let y = seed(-D::ONE, D::ONE, 16, 24)?;
    let mut monomial = [const { D::ZERO }; 17];
    monomial[0] = D::ONE;
    let outer = y.polynomial(&monomial)?;
    let half = D::new(5, 1);
    let x = seed(-&half, half.clone(), 1, 32)?;
    let z = outer.compose(&x.add(&x.constant(half.clone())?)?)?;
    // Retaining order one still requires every power of (1/2 + x)^16.
    let constant = (0..16).fold(D::ONE, |a, _| a * &half);
    let slope = &constant * D::from(32);
    assert_eq!(z.coefficients().len(), 2);
    assert_eq!(z.coefficients()[0], Bounds::singleton(constant)?);
    assert_eq!(z.coefficients()[1], Bounds::singleton(slope)?);
    assert!(z.range_on(&Bounds::singleton(half)?)?.contains(D::ONE));
    assert!(!z.remainder().is_singleton());

    // Order 16 composed with itself has true degree 256.
    let high = outer.compose(&outer)?;
    assert_eq!(high.coefficients().len(), 17);
    assert_eq!(high.remainder(), &Bounds::new(D::ZERO, D::ONE)?);
    assert!(high.range()?.contains(D::ONE));
    Ok(())
}

#[test]
fn both_signed_remainders_survive_and_integrate() -> Test {
    let x = seed(-D::ONE, D::ONE, 1, 16)?;
    let inner = x.mul(&x)?;
    let y = seed(-D::ONE, D::ONE, 1, 20)?;
    let negative = y.constant(D::ZERO)?.sub(&y.mul(&y)?)?;
    let outer = y.add(&negative)?;
    // The inner polynomial is zero with tail [0,1]. The outer linear
    // term passes this tail through and the outer tail adds [−1,0] once.
    let z = outer.compose(&inner)?;
    let both = Bounds::new(-D::ONE, D::ONE)?;
    assert_eq!(z.remainder(), &both);
    assert_eq!(z.range_on(&Bounds::singleton(D::ZERO)?)?, both);
    let minus = negative.compose(&inner)?;
    assert_eq!(minus.remainder(), &Bounds::new(-D::ONE, D::ZERO)?);
    assert_eq!(minus.integral()?, Bounds::new(D::from(-2), D::ZERO)?);
    let zero = Bounds::singleton(D::ZERO)?;
    assert!(minus.coefficients().iter().all(|c| c == &zero));
    Ok(())
}

#[test]
fn require_full_inner_range_including_endpoints_and_error() -> Test {
    let y = seed(D::ZERO, D::ONE, 2, 16)?;
    let x = seed(-D::ONE, D::ONE, 1, 12)?;
    for value in [D::ZERO, D::ONE] {
        let at = y.compose(&x.constant(value.clone())?)?;
        assert_eq!(at.range()?, Bounds::singleton(value)?);
    }
    let constant = y.constant(D::ZERO)?;
    for value in [D::from(-1), D::from(2)] {
        let result = constant.compose(&x.constant(value)?);
        assert!(matches!(result, Err(RealError::Domain)));
    }
    for a in [-1, 1] {
        let touch = seed(D::from(a), D::from(a + 1), 2, 12)?;
        assert!(matches!(y.compose(&touch), Err(RealError::Unresolved)));
    }
    let narrow = seed(D::ZERO, D::ZERO, 2, 16)?;
    let square = x.mul(&x)?;
    assert!(matches!(
        narrow.compose(&square),
        Err(RealError::Unresolved)
    ));

    // At one digit, 0.12 is enclosed by [0.1, 0.2]. Its exact value
    // belongs to [0.11, 0.13] but the enclosure does not fit.
    let small = seed(D::new(11, 2), D::new(13, 2), 1, 12)?;
    let coarse = seed(D::ZERO, D::ONE, 1, 1)?.constant(D::new(12, 2))?;
    assert!(matches!(small.compose(&coarse), Err(RealError::Unresolved)));
    let fine = seed(D::ZERO, D::ONE, 1, 2)?.constant(D::new(12, 2))?;
    assert_eq!(small.compose(&fine)?.range()?, fine.range()?);
    Ok(())
}

#[test]
fn exact_polynomial_grid_at_mixed_precisions() -> Test {
    for (n, p, m, q) in [(1, 1, 1, 4), (2, 2, 3, 1), (4, 4, 4, 6), (6, 16, 3, 20)] {
        let x = seed(D::new(-75, 2), D::new(75, 2), n, p)?;
        let y = seed(D::from(-10), D::from(10), m, q)?;
        let inner = x.polynomial(&[D::from(3), -D::ONE, D::new(-2, 1)])?;
        let outer = y.polynomial(&[D::from(2), D::ZERO, D::from(-3), D::ONE])?;
        let z = outer.compose(&inner)?;
        let range = z.range()?;
        for i in -75..=75 {
            let t = D::new(i, 2);
            let u = (D::from(3) * &t - D::ONE) * &t - D::new(2, 1);
            let expected = (D::from(2) * &u * &u - D::from(3)) * &u + D::ONE;
            assert!(range.contains(expected.clone()));
            let value = z.range_on(&Bounds::singleton(t)?)?;
            assert!(value.contains(expected));
        }
    }
    Ok(())
}

#[test]
fn exponential_outer_model_against_arb() -> Test {
    let y = seed(D::new(-25, 2), D::new(25, 2), 16, 40)?;
    let outer = y.exp()?;
    for n in [1, 4, 8, 16] {
        let x = seed(D::new(-125, 3), D::new(125, 3), n, 30)?;
        let square = x.mul(&x)?;
        let inner = x.sub(&square.mul(&square)?)?;
        let z = outer.compose(&inner)?;
        for line in include_str!("taylor.txt")
            .lines()
            .filter(|s| !s.starts_with('#'))
        {
            let mut parts = line.split_whitespace();
            let i: i128 = parts.next().ok_or("index")?.parse()?;
            let t = Bounds::singleton(D::new(i * 3125, 5))?;
            let lo = parts.nth(2).ok_or("lo")?.parse()?;
            let hi = parts.next().ok_or("hi")?.parse()?;
            assert!(z.range_on(&t)?.encloses(Bounds::new(lo, hi)?));
        }
    }
    Ok(())
}
