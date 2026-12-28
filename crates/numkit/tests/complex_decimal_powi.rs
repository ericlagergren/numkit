//! Integer powers of finite complex decimals.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal as D, MAX_EXPONENT, Rounding, Status};

type Z = Complex<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn gaussian_integer_powers() -> Test {
    // Multiply linearly in i128. For negative n use the conjugate of the
    // positive power and divide by the exact power of the squared norm.
    let mut cx = Context::new(14)?;
    let mut reference = cx;
    for a in -3i128..=3 {
        for b in -3i128..=3 {
            if a == 0 && b == 0 {
                continue;
            }
            let z = Z::new(D::from(a), D::from(b));
            for n in -6i32..=7 {
                let (mut x, mut y) = (1, 0);
                for _ in 0..n.unsigned_abs() {
                    (x, y) = (x * a - y * b, x * b + y * a);
                }
                let den = if n < 0 {
                    y = -y;
                    D::from((a * a + b * b).pow(n.unsigned_abs()))
                } else {
                    D::ONE
                };
                let re = reference.div(&D::from(x), &den);
                let im = reference.div(&D::from(y), &den);
                assert_eq!(z.powi_with(n, &mut cx)?, Z::new(re, im), "{a} {b} {n}");
            }
        }
    }
    Ok(())
}

#[test]
fn zero_poles_and_full_width_exponents() -> Test {
    let zero = Z::new(-D::ZERO, D::ZERO);
    let one = Z::new(D::ONE, D::ZERO);
    let i = Z::new(D::ZERO, D::ONE);
    let mut cx = Context::UNLIMITED;
    cx.raise(Status::OVERFLOW);
    assert_eq!(zero.powi_with(0, &mut cx), Err(ConversionError::Invalid));
    let pole = zero.powi_with(i32::MIN, &mut cx);
    assert_eq!(pole, Err(ConversionError::DivisionByZero));
    let value = zero.powi_with(3, &mut cx)?;
    assert_eq!(value, zero);
    assert!(!value.re.is_sign_negative() && !value.im.is_sign_negative());
    for special in [D::INFINITY, D::NAN, D::SNAN] {
        let invalid = Z::new(special, D::ZERO);
        let result = invalid.powi_with(0, &mut cx);
        assert_eq!(result, Err(ConversionError::NonFinite));
    }
    assert_eq!(i.powi_with(i32::MIN, &mut cx)?, one);
    assert_eq!(i.powi_with(i32::MAX, &mut cx)?, i.conj());
    assert_eq!(cx.clear_status(), Status::OVERFLOW);
    let thirds = Z::new(D::from(3), D::ZERO);
    let result = thirds.powi_with(-3, &mut cx);
    assert_eq!(result, Err(ConversionError::Invalid));
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn staged_rounding_and_flags() -> Test {
    // (1.25 - 0.5i)^3 = 1.015625 - 2.21875i.
    let z = Z::new(D::new(125, 2), D::new(-5, 1));
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor);
    cx.traps = Status::INEXACT;
    cx.raise(Status::DIVISION_BY_ZERO);
    let floor = Z::new(D::new(101, 2), D::new(-222, 2));
    assert_eq!(z.powi_with(3, &mut cx)?, floor);
    assert_eq!(cx.precision(), 3);
    assert_eq!(cx.exponents(), (-2, 2));
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    let flags = Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED;
    assert_eq!(cx.clear_status(), flags);

    // Exponent one still rounds both components, even on overflow.
    let wide = Z::new(D::from(10000), D::new(1, 5));
    assert_eq!(wide.powi_with(1, &mut cx), Err(ConversionError::Range));
    let flags = cx.clear_status();
    assert!(flags.contains(Status::OVERFLOW | Status::UNDERFLOW));

    // Unlike a final underflow, a lost intermediate cannot be used.
    let tiny = Z::new(D::new(1, 2), D::ZERO);
    assert!(tiny.powi_with(3, &mut cx)?.re.is_zero());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let small: D = format!("1e-{MAX_EXPONENT}").parse()?;
    let tiny = Z::new(small.clone(), small);
    assert_eq!(tiny.powi_with(3, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}
