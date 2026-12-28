//! Odd and mixed degrees in measured F densities.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT, Rational as Q};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(x: SetImage) -> Result<Bounds> {
    match x {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn arb_values_and_recovered_tails() -> Result {
    let mut count = 0;
    for row in include_str!("f_odd_density.txt").lines() {
        let [i, j, x, a, b]: [&str; 5] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing density field")?;
        let p = if i == "65" && j == "65" && x == "1" {
            256
        } else {
            34
        };
        let mut cx = Context::new(p)?;
        let expected = Bounds::new(a.parse()?, b.parse()?)?.round_with(&mut cx)?;
        let y = point(x.parse()?)?.f_pdf_at(i.parse()?, j.parse()?, p)?;
        let actual = defined(y)?;
        // At a grid boundary such as x=10^120 with (1,2), the
        // directed products may straddle a power of ten.
        let (l, h) = expected.as_bounds();
        let outer = Bounds::new(cx.next_minus(l), cx.next_plus(h))?;
        assert!(actual.encloses(expected), "{i} {j} {x}");
        assert!(outer.encloses(actual), "{i} {j} {x}");
        count += 1;
    }
    assert_eq!(count, 57);
    Ok(())
}

fn ratio(i: u32, j: u32) -> Result<Q> {
    Ok(Q::new(i128::from(i), u128::from(j))?)
}

/// At the peak, y = ix/j = (i−2)/(j+2). Square the density to
/// remove square roots. Retain π² on the left when i,j are both odd.
/// Build 1/B by recurrence from B(1/2,1/2)=π or B(1/2,1)=2.
fn square(i: u32, j: u32) -> Result<Q> {
    let mut a = 2 - i % 2;
    let mut b = 2 - j % 2;
    let mut factor = ratio(i, j)?;
    if a + b == 3 {
        factor *= ratio(1, 2)?;
    }
    while a < i {
        factor *= ratio(a + b, a)?;
        a += 2;
    }
    while b < j {
        factor *= ratio(a + b, b)?;
        b += 2;
    }
    let y = ratio(i - 2, j + 2)?;
    let num = &factor * &factor * y.checked_powi(i32::try_from(i - 2)?)?;
    let den = (Q::ONE + y).checked_powi(i32::try_from(i + j)?)?;
    Ok(num.checked_div(&den)?)
}

#[test]
fn every_numerator_with_interior_peak_on_the_unit_interval() -> Result {
    let unit = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let pi_lo = "3.14159265358979323846264338327950288419716939937510"
        .parse::<D>()?
        .to_rational()?;
    let pi_hi = &pi_lo + D::new(1, 50).to_rational()?;
    let tolerance = D::new(2, 15).to_rational()?;
    let mut count = 0;
    for i in 3..=129u32 {
        for j in [1, 2].into_iter().chain((i <= 127).then_some(130 - i)) {
            if i + j > 130 || (i.is_multiple_of(2) && j.is_multiple_of(2)) {
                continue;
            }
            let expected = square(i, j)?;
            let y = defined(unit.f_pdf_at(i, j, 16)?)?;
            let (a, b) = y.into_bounds();
            assert!(a.is_zero());
            let mut hi = b.to_rational()?;
            let mut lo = &hi - &hi * &tolerance;
            if i % 2 == 1 && j % 2 == 1 {
                lo *= &pi_hi;
                hi *= &pi_lo;
            }
            assert!(&lo * &lo <= expected && expected <= &hi * &hi, "{i} {j}");
            count += 1;
        }
    }
    assert_eq!(count, 253);
    Ok(())
}

#[test]
fn reciprocal_change_of_variables_without_squaring_large_arguments() -> Result {
    let mut cx = Context::new(64)?;
    for (i, j) in [(1, 1), (1, 2), (2, 1), (1, 129), (129, 1), (3, 4), (5, 7)] {
        for k in [1, 120, 600_000_000_000_000_000i64] {
            if k > 120 && j != 1 {
                continue;
            }
            let x = D::from_parts(false, 1u8.into(), k)?;
            let inv = D::from_parts(false, 1u8.into(), -k)?;
            let y = defined(point(x.clone())?.f_pdf_at(i, j, 24)?)?;
            let z = defined(point(inv)?.f_pdf_at(j, i, 24)?)?;
            assert!(!y.contains_zero() && !z.contains_zero());
            let t = Bounds::singleton(x)?;
            let scaled = y.mul_with(&t, &mut cx)?.mul_with(&t, &mut cx)?;
            assert!(scaled.intersection(z).is_some(), "{i} {j} {k}");
        }
    }
    Ok(())
}

#[test]
fn support_and_singular_contacts() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    for t in [D::ZERO, -D::ZERO] {
        let x = point(t)?;
        assert_eq!(x.f_pdf_at(1, 1, 8)?, SetImage::Undefined);
        assert_eq!(defined(x.f_pdf_at(2, 1, 8)?)?, Bounds::singleton(D::ONE)?);
        assert_eq!(defined(x.f_pdf_at(3, 2, 8)?)?, zero);
    }
    let negative = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let positive = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    assert_eq!(defined(point(-D::ONE)?.f_pdf_at(1, 1, 8)?)?, zero);
    assert_eq!(
        negative.f_pdf_at(1, 1, 8)?,
        SetImage::Partial(PartialRange::Bounded(zero))
    );
    assert_eq!(
        positive.f_pdf_at(1, 1, 8)?,
        SetImage::Partial(PartialRange::AtLeast(D::new(15915494, 8)))
    );
    assert_eq!(
        mixed.f_pdf_at(1, 1, 8)?,
        SetImage::Partial(PartialRange::AtLeast(D::ZERO))
    );
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    assert_eq!(defined(negative.f_pdf_at(2, 1, 8)?)?, unit);
    assert_eq!(defined(mixed.f_pdf_at(2, 1, 8)?)?, unit);
    Ok(())
}

#[test]
fn projection_exhaustion_and_limits() -> Result {
    let tiny = |v: u8, k| D::from_parts(false, v.into(), -MAX_EXPONENT - k);
    for i in [1, 3] {
        let b = Ball::new(tiny(2, 96)?, tiny(1, 96)?)?;
        let interval = RealSet::from(Bounds::new(tiny(1, 96)?, tiny(3, 96)?)?);
        let value = defined(RealSet::from(b).f_pdf_at(i, 2, 12)?)?;
        assert_eq!(value, defined(interval.f_pdf_at(i, 2, 12)?)?);
        assert!(!value.contains_zero());
        let lost = RealSet::from(Ball::new(tiny(2, 8300)?, tiny(1, 8300)?)?);
        assert_eq!(lost.f_pdf_at(i, 1, 8), Err(RealError::Unresolved));
    }
    let empty = RealSet::Empty;
    assert_eq!(empty.f_pdf_at(1, 129, 256)?, SetImage::Empty);
    assert_eq!(empty.f_pdf_at(0, 1, 8), Err(RealError::Domain));
    for (i, j, p) in [
        (1, 130, 8),
        (1, 1, 0),
        (1, 2, 257),
        (u32::MAX, 1, 10),
        (1, 1, usize::MAX),
    ] {
        assert_eq!(empty.f_pdf_at(i, j, p), Err(RealError::Limit));
    }
    Ok(())
}
