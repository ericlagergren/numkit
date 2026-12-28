//! Measured integer beta densities against exact values and support limits.

use numkit::{Ball, Context, Decimal as D, Rational};
use numkit_real::{Bounds, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn density(x: &RealSet, a: u32, b: u32, p: usize) -> Result<Bounds> {
    match x.beta_pdf_at(a, b, p)? {
        SetImage::Defined(range) => Ok(range),
        other => Err(format!("expected defined density, got {other:?}").into()),
    }
}

#[test]
fn every_shape_at_one_half() -> Result {
    let half = RealSet::from(Bounds::singleton(D::new(5, 1))?);
    let mut count = 0;
    // B(1,s) = 1/s. At fixed a+b, B(a+1,b-1) = a B(a,b)/(b-1).
    // Intermediate numerators are bounded by 64² times 2^63.
    for s in 1..=64u32 {
        let mut factor = i128::from(s);
        for a in 1..=s {
            let b = s + 1 - a;
            let exact = Rational::new(factor, 1u128 << (s - 1))?.to_decimal_exact()?;
            assert_eq!(density(&half, a, b, 80)?, Bounds::singleton(exact)?);
            factor = factor * i128::from(b - 1) / i128::from(a);
            count += 1;
        }
    }
    assert_eq!(count, 2080);
    Ok(())
}

#[test]
fn interior_peak_reflection_and_direct_scaling() -> Result {
    let x = RealSet::from(Ball::new(D::new(5, 1), D::new(25, 2))?);
    // 12 x (1-x)^2 on [1/4,3/4] has its minimum 9/16 at 3/4
    // and maximum 16/9 at 1/3.
    let expected = Bounds::new(D::new(5625, 4), D::new(1777778, 6))?;
    assert_eq!(density(&x, 2, 3, 7)?, expected);
    assert_eq!(density(&x, 3, 2, 7)?, expected);

    // f(0.11) = 0.5874. Rounding the intermediate mass at two
    // digits before multiplying by three would give [0.57,0.60].
    let x = RealSet::from(Bounds::singleton(D::new(11, 2))?);
    assert_eq!(
        density(&x, 2, 2, 2)?,
        Bounds::new(D::new(58, 2), D::new(59, 2))?
    );

    let radius = D::new(1, 120);
    let c = Context::UNLIMITED.clone().sub(&D::ONE, &D::new(2, 120));
    let right = RealSet::from(Ball::new(c, radius.clone())?);
    let left = RealSet::from(Ball::new(D::new(2, 120), radius)?);
    let tiny = Bounds::new(D::new(64, 7560), D::new(64 * 3i128.pow(63), 7560))?;
    assert_eq!(density(&right, 1, 64, 34)?, tiny);
    assert_eq!(density(&left, 64, 1, 34)?, tiny);
    Ok(())
}

#[test]
fn boundary_contacts_and_uniform_law() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let point0 = RealSet::from(zero.clone());
    let point1 = RealSet::from(one.clone());
    let extended = RealSet::from(Bounds::new(-D::ONE, D::from(2))?);
    let left = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let right = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    let exterior = RealSet::from(Ball::new(D::from(3), D::ONE)?);
    let high = Bounds::singleton(D::from(64))?;
    assert_eq!(density(&point0, 1, 64, 2)?, high);
    assert_eq!(density(&point1, 64, 1, 2)?, high);
    assert_eq!(density(&point1, 1, 64, 2)?, zero);
    assert_eq!(density(&point0, 64, 1, 2)?, zero);
    let contact = Bounds::new(D::ZERO, D::from(64))?;
    assert_eq!(density(&left, 1, 64, 2)?, contact);
    assert_eq!(density(&right, 64, 1, 2)?, contact);
    assert_eq!(
        density(&extended, 2, 2, 8)?,
        Bounds::new(D::ZERO, D::new(15, 1))?
    );
    assert_eq!(density(&exterior, 1, 1, 16)?, zero);
    for input in [extended, left, right] {
        assert_eq!(density(&input, 1, 1, 1)?, unit);
    }
    let deep = RealSet::from(Ball::new(D::new(5, 1), D::new(1, 11_000_000))?);
    for input in [deep, point0, point1, RealSet::from(unit)] {
        assert_eq!(density(&input, 1, 1, 4096)?, one);
    }
    Ok(())
}

#[test]
fn parameters_checked_before_empty_measurements() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.beta_pdf_at(64, 1, 4096)?, SetImage::Empty);
    for (a, b) in [(0, 1), (1, 0)] {
        assert_eq!(x.beta_pdf_at(a, b, 8), Err(RealError::Domain));
    }
    for (a, b, p) in [
        (1, 65, 1),
        (2, 64, 1),
        (u32::MAX, 1, 8),
        (1, 1, 0),
        (1, 1, 4097),
    ] {
        assert_eq!(x.beta_pdf_at(a, b, p), Err(RealError::Limit));
    }
    Ok(())
}
