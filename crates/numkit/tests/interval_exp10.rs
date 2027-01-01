//! Decimal base-ten exponential enclosures with independent exact witnesses.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval as E, Interval,
    Rational as Q, Rounding, Status,
};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn fractional_powers_against_exact_rationals() -> Test {
    // 10^(n/d) is the unique positive d-th root of the exact ratio 10^n.
    for p in [1, 4, 16, 50] {
        let mut cx = Context::new(p)?.with_rounding(Rounding::ZeroFiveUp);
        for den in [2, 4, 5, 8, 10] {
            for n in -20..=20 {
                let x = D::new(i128::from(n * 1000 / den), 3);
                let point = Interval::singleton(x)?;
                let image = point.exp10_with(&mut cx)?;
                let exact = Q::from_integer(10).checked_powi(n)?;
                let (lo, hi) = image.as_bounds();
                assert!(*lo > D::ZERO);
                assert!(
                    lo.to_rational()?.checked_powi(den)? <= exact,
                    "{n}/{den} {lo}"
                );
                assert!(
                    hi.to_rational()?.checked_powi(den)? >= exact,
                    "{n}/{den} {hi}"
                );
                assert_eq!(E::from(point).exp10_with(&mut cx)?, E::from(image));
                if n % den == 0 {
                    assert!(cx.status().is_empty());
                } else {
                    assert!(cx.status().contains(Status::INEXACT | Status::ROUNDED));
                }
                cx.clear_status();
            }
        }
        assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
    }
    Ok(())
}

#[test]
fn rays_domain_and_budget() -> Test {
    let mut cx = Context::UNLIMITED;
    let ray = E::new(None, Some(D::from(2)));
    assert_eq!(
        ray.exp10_with(&mut cx)?,
        E::new(Some(D::ZERO), Some(D::from(100))).weaken(Decoration::Dac)
    );
    assert_eq!(
        E::<D>::entire().exp10_with(&mut cx)?,
        E::new(Some(D::ZERO), None)
    );
    for x in [E::<D>::empty(), E::nai()] {
        assert_eq!(x.exp10_with(&mut cx)?, x);
    }
    assert!(cx.status().is_empty());
    let x = E::new(Some(D::new(-5, 1)), None).weaken(Decoration::Def);
    assert_eq!(x.exp10_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
    let mut cx = Context::new(6)?.with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        x.exp10_with(&mut cx)?,
        E::new(Some(D::new(316227, 6)), None).weaken(Decoration::Def)
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn final_exponent_limits_and_tiny_inputs() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let huge = E::new(Some(D::new(35, 1)), None);
    assert_eq!(huge.exp10_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    // The intermediate argument exceeds the destination range on the
    // negative side. Only the final underflow should reach the caller.
    let tiny = Interval::singleton(D::new(-5005, 1))?;
    assert_eq!(
        tiny.exp10_with(&mut cx)?.into_bounds(),
        (D::ZERO, D::new(1, 4))
    );
    assert!(cx.status().contains(Status::UNDERFLOW | Status::INEXACT));
    assert!(!cx.clear_status().contains(Status::OVERFLOW));
    for exponent in ["-9999999999999999999.5", "-1E+100"] {
        let x = Interval::singleton(exponent.parse::<D>()?)?;
        assert_eq!(
            x.exp10_with(&mut cx)?.into_bounds(),
            (D::ZERO, D::new(1, 4))
        );
        assert!(cx.clear_status().contains(Status::UNDERFLOW));
    }
    let near = Interval::new(D::new(-1, 100_000_000), D::new(1, 100_000_000))?;
    assert_eq!(
        near.exp10_with(&mut cx)?.into_bounds(),
        (D::new(999, 3), D::new(101, 2))
    );
    Ok(())
}

#[test]
fn clamp_zero_limit() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let result = E::<D>::entire().exp10_with(&mut cx)?;
    let (lo, hi) = result.into_bounds().ok_or("missing exponential bounds")?;
    assert_eq!(lo.ok_or("missing lower limit")?.exponent(), -2);
    assert_eq!(hi, None);
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}
