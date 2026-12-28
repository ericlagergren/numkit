//! Independent rational mode and tail checks for Fisher and Student densities.

use numkit::{Ball, Decimal as D, MAX_EXPONENT, Rational as Q};
use numkit_real::{Bounds, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn ratio(a: u32, b: u32) -> Result<Q> {
    Ok(Q::new(i128::from(a), u128::from(b))?)
}

/// With y = a x / b, evaluate (a/b) y^(a−1) / (B(a,b) (1+y)^(a+b)).
fn fisher(a: u32, b: u32, y: Q) -> Result<Q> {
    let mut norm = Q::from_integer(i128::from(b));
    for j in 1..a {
        norm *= ratio(j + b, j)?;
    }
    let power = if a == 1 {
        Q::ONE
    } else {
        y.checked_powi(i32::try_from(a - 1)?)?
    };
    let den = (Q::ONE + y).checked_powi(i32::try_from(a + b)?)?;
    Ok((ratio(a, b)? * norm * power).checked_div(&den)?)
}

#[test]
fn all_fisher_modes_and_reciprocal_tails() -> Result {
    // Every supported law has its unique mode in [0,1].
    let unit = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let tolerance = D::new(2, 15).to_rational()?;
    let mut count = 0;
    for a in 1..=64 {
        for b in 1..=65 - a {
            let mode = fisher(a, b, ratio(a - 1, b + 1)?)?;
            let bounds = defined(unit.f_pdf_at(2 * a, 2 * b, 16)?)?;
            let top = bounds.as_bounds().1.to_rational()?;
            assert!(top >= mode && &top - &mode <= &mode * &tolerance);
            count += 1;
        }
    }
    assert_eq!(count, 2080);

    for (a, b) in [(1, 1), (1, 64), (64, 1), (3, 5), (32, 33)] {
        for arg in [D::new(1, 120), D::new(25, 2), D::from(3), D::new(1, -120)] {
            let y = ratio(a, b)? * arg.to_rational()?;
            let expected = fisher(a, b, y)?;
            let value = defined(point(arg)?.f_pdf_at(2 * a, 2 * b, 16)?)?;
            let (l, h) = value.into_bounds();
            let lo = l.to_rational()?;
            let hi = h.to_rational()?;
            assert!(lo <= expected && expected <= hi);
            assert!(&hi - &lo <= &expected * &tolerance);
        }
    }
    Ok(())
}

#[test]
fn every_student_density_by_squared_recurrence() -> Result {
    // The squared peak obeys A(n+2) = A(n) (n+1)^2 / (n(n+2)).
    // For odd n include π² in A. Bracket π by truncating its
    // expansion at 100 places and adding a unit in the last place.
    let pi: D = "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679".parse()?;
    let pi_lo = pi.to_rational()?;
    let pi_hi = &pi_lo + D::new(1, 100).to_rational()?;
    for (start, mut peak) in [(1, Q::ONE), (2, ratio(1, 8)?)] {
        for n in (start..=64u32).step_by(2) {
            let nu = Q::from_integer(i128::from(n));
            for x in [D::ZERO, D::new(25, 1), D::new(1, -120)] {
                if x > D::from(3) && !matches!(n, 1 | 2 | 3 | 63 | 64) {
                    continue;
                }
                let value = defined(point(x.clone())?.student_t_pdf_at(n, 34)?)?;
                assert_eq!(value, defined(point(-&x)?.student_t_pdf_at(n, 34)?)?);
                let t = x.to_rational()?;
                let factor = nu.checked_div(&(&nu + &t * &t))?;
                let expected = &peak * factor.checked_powi(i32::try_from(n + 1)?)?;
                let (l, h) = value.into_bounds();
                let mut lo = l.to_rational()?;
                let mut hi = h.to_rational()?;
                assert!(lo > Q::ZERO && &hi - &lo <= &hi * D::new(2, 33).to_rational()?);
                if start == 1 {
                    lo *= &pi_hi;
                    hi *= &pi_lo;
                }
                assert!(
                    &lo * &lo <= expected && expected <= &hi * &hi,
                    "n={n}, x={x}"
                );
            }
            peak *= ratio((n + 1) * (n + 1), n * (n + 2))?;
        }
    }
    Ok(())
}

#[test]
fn zero_crossings_modes_and_extreme_exponents() -> Result {
    let ball = RealSet::from(Ball::new(D::ONE, D::from(3))?);
    for n in [1, 2, 7, 63, 64] {
        let range = defined(ball.student_t_pdf_at(n, 16)?)?;
        let peak = defined(point(D::ZERO)?.student_t_pdf_at(n, 16)?)?;
        let low = defined(point(D::from(4))?.student_t_pdf_at(n, 16)?)?;
        assert_eq!(range, low.hull(peak));
    }
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let negative = point(-D::ONE)?;
    let tangent = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    assert_eq!(defined(negative.f_pdf_at(2, 4, 8)?)?, zero);
    assert_eq!(defined(point(-D::ZERO)?.f_pdf_at(2, 4, 8)?)?, one);
    assert_eq!(defined(tangent.f_pdf_at(2, 4, 8)?)?, unit);
    assert_eq!(defined(tangent.f_pdf_at(4, 2, 8)?)?, zero);
    assert_eq!(defined(ball.f_pdf_at(2, 128, 16)?)?, unit);
    let big = point(D::from_parts(false, 9u8.into(), MAX_EXPONENT)?)?;
    for image in [big.student_t_pdf_at(64, 7)?, big.f_pdf_at(2, 2, 7)?] {
        let (lo, hi) = defined(image)?.into_bounds();
        assert!(lo.is_zero() && hi > D::ZERO);
    }
    Ok(())
}

#[test]
fn limits_checked_before_empty() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.f_pdf_at(2, 128, 4096)?, SetImage::Empty);
    assert_eq!(x.student_t_pdf_at(63, 256)?, SetImage::Empty);
    assert_eq!(x.student_t_pdf_at(0, 1), Err(RealError::Domain));
    assert_eq!(x.f_pdf_at(2, 0, 1), Err(RealError::Domain));
    for (a, b, p) in [(1, 2, 0), (2, 3, 257), (128, 4, 7), (2, 2, 0), (2, 2, 4097)] {
        assert_eq!(x.f_pdf_at(a, b, p), Err(RealError::Limit));
    }
    for (n, p) in [(65, 7), (64, 0), (64, 4097), (1, 257)] {
        assert_eq!(x.student_t_pdf_at(n, p), Err(RealError::Limit));
    }
    Ok(())
}
