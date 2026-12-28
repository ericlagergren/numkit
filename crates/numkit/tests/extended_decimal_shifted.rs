//! Decorated shifted exponentials and logarithms, including open domain cuts.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, MAX_EXPONENT, Rounding,
    Status,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpfr_images_and_rays() -> Test {
    let mut count = 0;
    for line in include_str!("interval_functions.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, _, a, b, lo, hi] = [(); 6].map(|_| fields.next().unwrap_or_default());
        let f = match op {
            "expm1" => E::exp_m1_with,
            "log1p" => E::ln_1p_with,
            _ => continue,
        };
        let (limit, decoration) = if op == "expm1" {
            (Some(-D::ONE), Decoration::Dac)
        } else {
            (None, Decoration::Trv)
        };
        let finite = E::new(Some(a.parse()?), Some(b.parse()?));
        let left = E::new(None, Some(b.parse()?));
        let right = E::new(Some(a.parse()?), None).weaken(Decoration::Def);
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 34, 70] {
            let mut cx = Context::new(p)?.with_rounding(Rounding::Down);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = E::new(Some(lower.clone()), Some(upper.clone()));
            assert_eq!(f(&finite, &mut cx)?, expected, "{p} {line}");
            let expected = E::new(limit.clone(), Some(upper)).weaken(decoration);
            assert_eq!(f(&left, &mut cx)?, expected, "left {p} {line}");
            let expected = E::new(Some(lower), None).weaken(Decoration::Def);
            assert_eq!(f(&right, &mut cx)?, expected, "right {p} {line}");
            assert_eq!(cx.rounding, Rounding::Down);
            count += 1;
        }
    }
    assert_eq!(count, 33);
    Ok(())
}

#[test]
fn clipped_before_arithmetic_and_poles() -> Test {
    let mut cx = Context::UNLIMITED;
    for x in [E::empty(), E::nai()] {
        assert_eq!(x.exp_m1_with(&mut cx)?, x);
        assert_eq!(x.ln_1p_with(&mut cx)?, x);
    }
    for hi in [D::from(-2), -D::ONE] {
        let invalid = E::new(None, Some(hi));
        assert_eq!(invalid.ln_1p_with(&mut cx)?, E::empty());
    }
    let entire = E::entire();
    let exp = E::new(Some(-D::ONE), None);
    assert_eq!(entire.exp_m1_with(&mut cx)?, exp);
    let all = entire.weaken(Decoration::Trv);
    assert_eq!(E::entire().ln_1p_with(&mut cx)?, all);
    assert_eq!(exp.ln_1p_with(&mut cx)?, all);
    let outside = D::from_parts(true, 1u8.into(), MAX_EXPONENT + 1)?;
    let x = E::new(Some(outside), Some(D::ZERO));
    let partial = E::new(None, Some(D::ZERO)).weaken(Decoration::Trv);
    assert_eq!(x.ln_1p_with(&mut cx)?, partial);
    assert!(cx.status().is_empty());

    let mut cx = Context::new(8)?.with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let near = format!("-0.{}", "9".repeat(500)).parse()?;
    let x = E::new(Some(-D::ONE), Some(near));
    let y = E::new(None, Some(D::new(-11512925, 4))).weaken(Decoration::Trv);
    assert_eq!(x.ln_1p_with(&mut cx)?, y);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
    Ok(())
}

#[test]
fn signed_zero_clamp_and_limits() -> Test {
    let mut cx = Context::UNLIMITED;
    let zero = E::new(Some(-D::ZERO), Some(D::ZERO));
    for f in [E::exp_m1_with, E::ln_1p_with] {
        let y = f(&zero, &mut cx)?;
        let (lo, hi) = y.as_bounds().ok_or("missing zero")?;
        assert!(lo.is_some_and(|x| x.is_zero() && x.is_sign_negative()));
        assert!(hi.is_some_and(|x| x.is_zero() && !x.is_sign_negative()));
        let right = E::new(Some(D::ONE), None);
        assert_eq!(f(&right, &mut cx), Err(ConversionError::Range));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let all = E::entire().exp_m1_with(&mut cx)?;
    let (lo, hi) = all.into_bounds().ok_or("missing image")?;
    let lower = lo.ok_or("missing lower limit")?;
    assert_eq!(lower, -D::ONE);
    assert_eq!(lower.exponent(), -2);
    assert_eq!(hi, None);
    assert_eq!(cx.clear_status(), Status::CLAMPED);

    // A required finite endpoint may saturate to a finite number.
    let high = E::new(Some(D::from(5)), None);
    assert_eq!(high.exp_m1_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let near = format!("-0.{}", "9".repeat(500)).parse()?;
    let left = E::new(None, Some(near));
    assert_eq!(left.ln_1p_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}
