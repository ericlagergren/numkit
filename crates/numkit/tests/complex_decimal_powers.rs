//! Principal powers, exact dispatch and independent decimal references.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal as D, Rounding, Status};

type Z = Complex<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn reference_components() -> Test {
    let mut count = 0;
    for row in include_str!("complex_decimal_powers.txt").lines() {
        let values = row
            .split_ascii_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()?;
        let [x, y, p, q, a, b] = values.as_slice() else {
            panic!("missing field")
        };
        let z = Z::new(x.clone(), y.clone());
        let w = Z::new(p.clone(), q.clone());
        for precision in [7, 34, 68] {
            for mode in [
                Rounding::HalfEven,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(precision)?.with_rounding(mode);
                let value = z.powc_with(&w, &mut cx)?;
                let expected = Z::new(cx.round(a), cx.round(b));
                assert_eq!(value, expected, "{z}^{w} at {precision} digits {mode:?}");
                if q.is_zero() {
                    assert_eq!(z.powf_with(p, &mut cx)?, value);
                }
                count += 2;
            }
        }
    }
    assert_eq!(count, 32 * 2 * 3 * 4);
    Ok(())
}

#[test]
fn zero_base_obeys_clamp() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let z = Z::new(D::ZERO, D::ZERO);
    let value = z.powf_with(&D::new(5, 1), &mut cx)?;
    assert_eq!(value, z);
    assert_eq!((value.re.exponent(), value.im.exponent()), (-2, -2));
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

#[test]
fn exact_exponents_and_quadrants() -> Test {
    let i = Z::new(D::ZERO, D::ONE);
    let one = Z::new(D::ONE, D::ZERO);
    let mut cx = Context::UNLIMITED;
    for n in [i32::MIN, -5, 0, 2, i32::MAX] {
        let exponent = format!("{n}.000").parse()?;
        let w = Z::new(exponent, -D::ZERO);
        let expected = i.powi_with(n, &mut cx)?;
        assert_eq!(i.powf_with(&w.re, &mut cx)?, expected);
        assert_eq!(i.powc_with(&w, &mut cx)?, expected);
    }
    let half = D::new(5, 1);
    let lower = Z::new(D::from(-4), -D::ZERO);
    let root = lower.powf_with(&half, &mut cx)?;
    assert_eq!(root, Z::new(D::ZERO, D::from(-2)));
    assert!(!root.re.is_sign_negative());
    let odd = "9".repeat(120).parse()?;
    assert_eq!(i.powf_with(&odd, &mut cx)?, i.clone().conj());
    assert_eq!(i.powf_with(&(-odd), &mut cx)?, i);
    assert_eq!(i.powf_with(&"1e100000".parse()?, &mut cx)?, one);
    assert_eq!(cx.status(), Status::EMPTY);

    // A rounded argument of π/4 would give a spurious component.
    let diagonal = Z::new(D::ONE, D::ONE);
    let mut cx = Context::new(12)?;
    let p = D::from(1u64 << 31);
    let power = diagonal.powf_with(&p, &mut cx)?;
    assert!(power.im.is_zero());
    assert_eq!(power.re.adjusted(), 323_228_496);
    Ok(())
}

#[test]
fn signed_cut_and_narrow_final_range() -> Test {
    let i = Z::new(D::ZERO, D::ONE);
    let mut cx = Context::new(12)?;
    for (negative, expected) in [(false, "0.0432139182638"), (true, "23.1406926328")] {
        let z = Z::new(-D::ONE, D::ZERO.with_sign(negative));
        let v = z.powc_with(&i, &mut cx)?;
        assert_eq!(v.re, expected.parse::<D>()?);
        assert!(v.im.is_zero());
        assert_eq!(v.im.is_sign_negative(), negative);
        let z = Z::new(D::ONE, z.im);
        let v = z.powf_with(&D::new(-25, 2), &mut cx)?;
        assert_eq!(v.re, D::ONE);
        assert!(v.im.is_zero());
        assert_eq!(v.im.is_sign_negative(), !negative);
    }

    // The radius exceeds 1,000 but each component is 830.485...
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor);
    cx.traps = Status::INEXACT;
    cx.raise(Status::DIVISION_BY_ZERO);
    let z = Z::new(-D::ONE, D::ZERO);
    let w = Z::new(D::new(25, 2), D::new(-225, 2));
    let value = z.powc_with(&w, &mut cx)?;
    assert_eq!(value, Z::new(D::from(830), D::from(830)));
    assert_eq!(cx.exponents(), (-2, 2));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    let flags = Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED;
    assert_eq!(cx.clear_status(), flags);
    let w = Z::new(w.re, D::from(-3));
    assert_eq!(z.powc_with(&w, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn validation_and_deep_exponents() -> Test {
    let zero = Z::new(-D::ZERO, -D::ZERO);
    let z = Z::new(D::ONE, D::ONE);
    let mut cx = Context::new(12)?;
    cx.raise(Status::INEXACT);
    for special in [D::NAN, D::SNAN, D::INFINITY] {
        let w = Z::new(D::ONE, special.clone());
        assert_eq!(w.powc_with(&z, &mut cx), Err(ConversionError::NonFinite));
        assert_eq!(z.powc_with(&w, &mut cx), Err(ConversionError::NonFinite));
        let bad = zero.powf_with(&special, &mut cx);
        assert_eq!(bad, Err(ConversionError::NonFinite));
    }
    let tiny = D::new(1, 80);
    let value = zero.powf_with(&tiny, &mut cx)?;
    assert_eq!(value, zero);
    assert!(!value.re.is_sign_negative() && !value.im.is_sign_negative());
    let pole = zero.powf_with(&(-tiny), &mut cx);
    assert_eq!(pole, Err(ConversionError::DivisionByZero));
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(zero.powf_with(&D::ZERO, &mut cx), invalid);
    assert_eq!(zero.powc_with(&z, &mut cx), invalid);
    assert_eq!(cx.clear_status(), Status::INEXACT);
    let base = Z::new(-D::ONE, D::ZERO);
    let deep = D::new(1, 257);
    let value = base.powf_with(&deep, &mut cx)?;
    assert_eq!(value, Z::new(D::ONE, D::new(314_159_265_359, 268)));
    // The radius is one and the angle is 10^1000 atan(4/3).
    let unit = Z::new(D::new(6, 1), D::new(8, 1));
    let value = unit.powf_with(&D::new(1, -1000), &mut cx)?;
    assert_eq!(value.re, "-0.121521091494".parse()?);
    assert_eq!(value.im, "0.992588849586".parse()?);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let vast: D = "1e999999999999999".parse()?;
    assert_eq!(unit.powf_with(&vast, &mut cx), Err(ConversionError::Range));
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
