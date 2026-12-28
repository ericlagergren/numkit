//! Trigonometric functions against independent Acb references.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal, Rounding, Status};

type Z = Complex<Decimal>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn acb_rounding() -> Test {
    let mut count = 0;
    for line in include_str!("complex_decimal_trig.txt").lines() {
        let numbers = line
            .split_ascii_whitespace()
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(numbers.len(), 26);
        let z = Z::new(numbers[0].clone(), numbers[1].clone());
        for p in [7, 34, 68] {
            for mode in [
                Rounding::HalfEven,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let parts = [
                    z.sin_with(&mut cx)?,
                    z.cos_with(&mut cx)?,
                    z.tan_with(&mut cx)?,
                    z.sinh_with(&mut cx)?,
                    z.cosh_with(&mut cx)?,
                    z.tanh_with(&mut cx)?,
                ]
                .into_iter()
                .flat_map(|v| [v.re, v.im]);
                for (i, (result, bounds)) in parts.zip(numbers[2..].as_chunks::<2>().0).enumerate()
                {
                    let lo = cx.round(&bounds[0]);
                    assert_eq!(lo, cx.round(&bounds[1]), "reference too wide");
                    assert_eq!(result, lo, "{z} part {i} at {p} digits {mode:?}");
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 24 * 3 * 4 * 12);
    Ok(())
}

#[test]
fn signed_axes() -> Test {
    let mut cx = Context::new(20)?;
    for a in [false, true] {
        for b in [false, true] {
            let x = Decimal::ZERO.with_sign(a);
            let y = Decimal::ZERO.with_sign(b);
            let z = Z::new(x.clone(), y.clone());
            for f in [Z::sin_with, Z::sinh_with, Z::tan_with, Z::tanh_with] {
                let p = f(&z, &mut cx)?;
                assert_eq!(p, z);
                assert_eq!((p.re.is_sign_negative(), p.im.is_sign_negative()), (a, b));
            }
            for (p, neg) in [(z.cos_with(&mut cx)?, true), (z.cosh_with(&mut cx)?, false)] {
                assert_eq!(p.re, Decimal::ONE);
                assert!(p.im.is_zero());
                assert_eq!(p.im.is_sign_negative(), a ^ b ^ neg);
            }
            let u = Z::new(Decimal::from(2).with_sign(a), y);
            assert_eq!(u.sin_with(&mut cx)?.im.is_sign_negative(), !b);
            assert_eq!(u.cos_with(&mut cx)?.im.is_sign_negative(), !(a ^ b));
            let v = Z::new(x, u.re);
            assert_eq!(v.sinh_with(&mut cx)?.re.is_sign_negative(), !a);
        }
    }
    Ok(())
}

#[test]
fn origin_respects_quantum_limits() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let z = Z::new("-0e-99".parse()?, "0e99".parse()?);
    for f in [Z::tan_with, Z::tanh_with] {
        let w = f(&z, &mut cx)?;
        assert!(w.re.is_zero() && w.re.is_sign_negative());
        assert!(w.im.is_zero() && !w.im.is_sign_negative());
        assert_eq!((w.re.exponent(), w.im.exponent()), (-4, 2));
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for f in [Z::cos_with, Z::cosh_with] {
        let w = f(&z, &mut cx)?;
        assert_eq!(w.re, Decimal::ONE);
        assert_eq!((w.re.exponent(), w.im.exponent()), (-2, -2));
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    Ok(())
}

#[test]
fn staging_and_limits() -> Test {
    let mut narrow = Context::new(8)?.with_exponents(-10, 2)?;
    narrow.traps = Status::UNDERFLOW | Status::OVERFLOW;
    narrow.raise(Status::DIVISION_BY_ZERO);
    let mut wide = Context::new(8)?;
    // cosh(7.7) exceeds 1000 but both signed products fit.
    let z = Z::new(Decimal::new(78, 2), Decimal::new(77, 1));
    for f in [Z::sin_with, Z::cos_with, Z::tan_with] {
        assert_eq!(f(&z, &mut narrow)?, f(&z, &mut wide)?);
    }
    assert_eq!(narrow.check(), Ok(()));
    narrow.rounding = Rounding::Down;
    let z = Z::new(Decimal::new(1, 30), Decimal::from(9));
    assert_eq!(z.cos_with(&mut narrow), Err(ConversionError::Range));
    assert_eq!(narrow.check(), Err(Status::OVERFLOW | Status::UNDERFLOW));
    assert!(narrow.status().contains(Status::DIVISION_BY_ZERO));
    assert_eq!(narrow.exponents(), (-10, 2));
    assert_eq!(narrow.rounding, Rounding::Down);
    let z = Z::new(Decimal::from(2), Decimal::new(1, 500));
    let v = z.tan_with(&mut wide)?;
    assert_eq!(v.re, wide.tan(&z.re));
    assert!(v.im > Decimal::ZERO && v.im.adjusted() == -500);
    Ok(())
}

#[test]
fn rejects_nonfinite_before_modifying_flags() -> Test {
    for f in [
        Z::sin_with,
        Z::cos_with,
        Z::tan_with,
        Z::sinh_with,
        Z::cosh_with,
        Z::tanh_with,
    ] {
        let mut cx = Context::new(8)?;
        cx.raise(Status::DIVISION_BY_ZERO);
        for z in [
            Z::new(Decimal::INFINITY, Decimal::ZERO),
            Z::new(Decimal::ONE, Decimal::NAN),
        ] {
            assert_eq!(f(&z, &mut cx), Err(ConversionError::NonFinite));
            assert_eq!(cx.status(), Status::DIVISION_BY_ZERO);
        }
    }
    Ok(())
}
