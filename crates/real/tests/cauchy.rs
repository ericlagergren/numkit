//! Standard Cauchy probabilities against rational alternating-series bounds.

use numkit::{Ball, Decimal as D, MAX_EXPONENT, Rational as Q};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

// Two consecutive exact partial sums with positive argument below one.
// The last term included in the lower sum has odd index and negative sign.
fn atan(x: Q, pairs: u32) -> Result<(Q, Q)> {
    let step = -(&x * &x);
    let mut power = x;
    let mut sum = Q::ZERO;
    for j in 0..2 * pairs {
        let term = &power * Q::new(1, u128::from(2 * j + 1))?;
        if j + 1 == 2 * pairs {
            return Ok((&sum + &term, sum));
        }
        sum += term;
        power *= &step;
    }
    Err("empty series".into())
}

// atan(1/2) + atan(1/3) = π/4, independent of the library's Machin formula.
fn pi() -> Result<(Q, Q)> {
    let (a, b) = atan(Q::new(1, 2)?, 72)?;
    let (c, d) = atan(Q::new(1, 3)?, 72)?;
    let four = Q::from_integer(4);
    Ok(((a + c) * &four, (b + d) * four))
}

fn compare(image: Bounds, lower: &Q, upper: &Q, p: usize) -> Result {
    let (l, h) = image.into_bounds();
    assert!(l >= D::ZERO && h <= D::ONE);
    let lo = l.to_rational()?;
    let hi = h.to_rational()?;
    assert!(&lo <= lower && upper <= &hi);
    let tolerance = D::new(2, p as i32 - 1).to_rational()?;
    assert!(&hi - &lo <= &hi * tolerance);
    Ok(())
}

#[test]
fn independent_tails_and_formula_boundaries() -> Result {
    let (pi_lo, pi_hi) = pi()?;
    let half = Q::new(1, 2)?;
    for t in [
        D::new(49, 2),
        D::new(5, 1),
        D::new(51, 2),
        D::new(199, 2),
        D::from(2),
        D::new(201, 2),
        D::from(5),
        D::from(239),
        D::new(1, -30),
        D::new(1, -120),
    ] {
        let x = t.to_rational()?;
        let arg = if t > D::ONE {
            Q::ONE.checked_div(&x)?
        } else {
            x
        };
        let pairs = if t.adjusted() >= 30 { 2 } else { 72 };
        let (a, b) = atan(arg, pairs)?;
        let l = a.checked_div(&pi_hi)?;
        let h = b.checked_div(&pi_lo)?;
        let (lo, hi) = if t > D::ONE {
            (l, h)
        } else {
            (&half - h, &half - l)
        };
        let x = point(t.clone())?;
        let y = point(-t)?;
        for p in [7, 34, 68] {
            let cdf = x.cauchy_cdf_at(p)?;
            let sf = x.cauchy_sf_at(p)?;
            assert_eq!(cdf, y.cauchy_sf_at(p)?);
            assert_eq!(sf, y.cauchy_cdf_at(p)?);
            compare(defined(sf)?, &lo, &hi, p)?;
            compare(defined(cdf)?, &(&Q::ONE - &hi), &(&Q::ONE - &lo), p)?;
        }
    }
    Ok(())
}

#[test]
fn exact_quarters_and_mixed_inputs() -> Result {
    let zero = point(-D::ZERO)?;
    let half = Bounds::singleton(D::new(5, 1))?;
    assert_eq!(defined(zero.cauchy_cdf_at(1)?)?, half);
    assert_eq!(defined(zero.cauchy_sf_at(4096)?)?, half);
    let unit = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    let middle = Bounds::new(D::new(25, 2), D::new(75, 2))?;
    assert_eq!(defined(unit.cauchy_cdf_at(2)?)?, middle);
    assert_eq!(defined(unit.cauchy_sf_at(2)?)?, middle);

    let interval = RealSet::from(Bounds::new(D::from(-4), D::from(8))?);
    let ball = RealSet::from(Ball::new(D::from(2), D::from(6))?);
    let left = point(D::from(-4))?;
    let right = point(D::from(8))?;
    let a = defined(left.cauchy_cdf_at(16)?)?;
    let b = defined(right.cauchy_cdf_at(16)?)?;
    let cdf = Bounds::new(a.into_bounds().0, b.into_bounds().1)?;
    let a = defined(right.cauchy_sf_at(16)?)?;
    let b = defined(left.cauchy_sf_at(16)?)?;
    let sf = Bounds::new(a.into_bounds().0, b.into_bounds().1)?;
    for x in [interval, ball] {
        assert_eq!(defined(x.cauchy_cdf_at(16)?)?, cdf);
        assert_eq!(defined(x.cauchy_sf_at(16)?)?, sf);
    }
    Ok(())
}

#[test]
fn reciprocal_underflow_and_sign() -> Result {
    for extra in [0, 1000] {
        let huge = D::from_parts(false, 9u8.into(), MAX_EXPONENT + extra)?;
        let x = point(huge.clone())?;
        let y = RealSet::from(Ball::new(-huge, D::ZERO)?);
        let small = defined(x.cauchy_sf_at(34)?)?;
        assert_eq!(small, defined(y.cauchy_cdf_at(34)?)?);
        let (lo, hi) = small.into_bounds();
        if extra == 0 {
            assert!(lo > D::ZERO);
            assert_eq!(hi.adjusted(), -MAX_EXPONENT - 2);
        } else {
            assert_eq!(lo, D::ZERO);
            assert!(hi > D::ZERO);
        }
        let large = defined(x.cauchy_cdf_at(34)?)?;
        assert_eq!(large, defined(y.cauchy_sf_at(34)?)?);
        assert!(large.contains(D::ONE));
    }
    Ok(())
}

#[test]
fn empty_and_precision() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.cauchy_cdf_at(4096)?, SetImage::Empty);
    assert_eq!(x.cauchy_sf_at(1)?, SetImage::Empty);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(x.cauchy_cdf_at(p), Err(RealError::Limit));
        assert_eq!(x.cauchy_sf_at(p), Err(RealError::Limit));
    }
    Ok(())
}
