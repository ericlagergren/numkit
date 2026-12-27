//! Principal branches, scaled formulas and independent Acb references.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal, MAX_EXPONENT, Rounding, Status};

type Z = Complex<Decimal>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn acb_rounding() -> Test {
    let mut count = 0;
    for line in include_str!("complex_decimal_functions.txt").lines() {
        let numbers = line
            .split_ascii_whitespace()
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(numbers.len(), 14);
        let z = Z::new(numbers[0].clone(), numbers[1].clone());
        for p in [7, 34, 68] {
            for mode in [
                Rounding::HalfEven,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let exp = z.exp_with(&mut cx)?;
                let log = z.ln_with(&mut cx)?;
                let root = z.sqrt_with(&mut cx)?;
                assert_eq!(log.im, z.arg_with(&mut cx)?);
                let parts = [exp.re, exp.im, log.re, log.im, root.re, root.im];
                for (i, (result, bounds)) in parts
                    .iter()
                    .zip(numbers[2..].as_chunks::<2>().0)
                    .enumerate()
                {
                    let lo = cx.round(&bounds[0]);
                    assert_eq!(lo, cx.round(&bounds[1]), "reference too wide");
                    assert_eq!(*result, lo, "{z} part {i} at {p} digits {mode:?}");
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 22 * 3 * 4 * 6);
    Ok(())
}

#[test]
fn axes_and_signed_origin() -> Test {
    let mut cx = Context::new(24)?;
    let pi = cx.pi();
    for neg in [false, true] {
        let y = Decimal::ZERO.with_sign(neg);
        let branch = pi.clone().with_sign(neg);
        for x in [
            Decimal::ZERO,
            -Decimal::ZERO,
            Decimal::from(4),
            Decimal::from(-4),
        ] {
            let left = x.is_sign_negative();
            let angle = if left { &branch } else { &y };
            let z = Z::new(x, y.clone());
            let arg = z.arg_with(&mut cx)?;
            assert_eq!(arg, *angle);
            assert_eq!(arg.is_sign_negative(), neg);
            let exp = z.exp_with(&mut cx)?;
            assert!(exp.im.is_zero());
            assert_eq!(exp.im.is_sign_negative(), neg);
            let root = z.sqrt_with(&mut cx)?;
            assert!(!root.re.is_sign_negative());
            assert_eq!(root.im.is_sign_negative(), neg);
            if z.re.is_zero() {
                assert!(root.re.is_zero() && root.im.is_zero());
                assert_eq!(z.ln_with(&mut cx), Err(ConversionError::DivisionByZero));
            } else {
                let log = z.ln_with(&mut cx)?;
                assert_eq!(log.im, *angle);
                assert_eq!(log.im.is_sign_negative(), neg);
                assert_eq!(root.re, Decimal::from(if left { 0 } else { 2 }));
                assert_eq!(root.im.abs(), Decimal::from(if left { 2 } else { 0 }));
            }
        }
    }
    Ok(())
}

#[test]
fn negative_axis_rounds_after_sign() -> Test {
    let z = Z::new(Decimal::new(-15625, 4), -Decimal::ZERO);
    for (mode, n) in [
        (Rounding::Floor, -13),
        (Rounding::Ceiling, -12),
        (Rounding::HalfFloor, -13),
        (Rounding::HalfCeiling, -12),
        (Rounding::HalfEven, -12),
    ] {
        let mut cx = Context::new(2)?.with_rounding(mode);
        assert_eq!(z.sqrt_with(&mut cx)?.im, Decimal::new(n, 1));
        assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
        for x in [Decimal::ZERO, -Decimal::ZERO] {
            let imaginary = Z::new(x, Decimal::new(-3125, 3));
            let root = imaginary.sqrt_with(&mut cx)?;
            assert_eq!(root.im, Decimal::new(n, 1));
            assert_eq!(root.re, cx.round(&Decimal::new(125, 2)));
        }
    }
    Ok(())
}

#[test]
fn tiny_component_and_unit_circle() -> Test {
    let mut cx = Context::new(24)?;
    let tiny = Decimal::new(1, 250);
    for x in [4, -4] {
        let z = Z::new(Decimal::from(x), -&tiny);
        let root = z.sqrt_with(&mut cx)?;
        let small = Decimal::new(25, 252);
        let large = Decimal::from(2);
        if x < 0 {
            assert_eq!(root, Z::new(small, -large));
        } else {
            assert_eq!(root, Z::new(large, -small));
        }
    }
    let z = Z::new(Decimal::ONE, tiny.clone());
    let log = z.ln_with(&mut cx)?;
    assert_eq!(log, Z::new(Decimal::new(5, 501), tiny));
    // Pre-rounding either square or the norm loses the perturbation.
    let unit = Z::new(Decimal::new(6, 1), Decimal::new(8, 1));
    assert_eq!(unit.ln_with(&mut cx)?.re, Decimal::ZERO);
    for sign in [-1, 1] {
        let eps = Decimal::new(sign, 180);
        let mut exact = Context::UNLIMITED;
        let z = Z::new(exact.add(&unit.re, &eps), unit.im.clone());
        assert_eq!(z.ln_with(&mut cx)?.re, Decimal::new(sign * 6, 181));
    }
    Ok(())
}

#[test]
fn scaled_intermediates_and_context_limits() -> Test {
    let mut narrow = Context::new(8)?.with_exponents(-2, 2)?;
    narrow.traps = Status::OVERFLOW | Status::UNDERFLOW;
    narrow.raise(Status::DIVISION_BY_ZERO);
    // exp(7) = 1096... overflows this context while both products fit.
    let z = Z::new(Decimal::from(7), Decimal::new(78, 2));
    let mut wide = Context::new(8)?;
    assert_eq!(z.exp_with(&mut narrow)?, z.exp_with(&mut wide)?);
    assert_eq!(narrow.check(), Ok(()));
    let z = Z::new(Decimal::from(8), Decimal::new(1, 30));
    narrow.rounding = Rounding::Down;
    assert_eq!(z.exp_with(&mut narrow), Err(ConversionError::Range));
    assert_eq!(narrow.check(), Err(Status::OVERFLOW | Status::UNDERFLOW));
    assert!(narrow.status().contains(Status::DIVISION_BY_ZERO));
    assert_eq!(narrow.rounding, Rounding::Down);
    assert_eq!(narrow.exponents(), (-2, 2));
    assert_eq!(narrow.precision(), 8);
    // A prior overflow must not make the next operation fail.
    let z = Z::new(Decimal::from(-3), Decimal::from(4));
    assert_eq!(
        z.sqrt_with(&mut narrow)?,
        Z::new(Decimal::ONE, Decimal::from(2))
    );
    Ok(())
}

#[test]
fn extreme_decimal_exponents() -> Test {
    let mut cx = Context::new(20)?;
    for e in [MAX_EXPONENT - 1, 1 - MAX_EXPONENT] {
        let x: Decimal = format!("3e{e}").parse()?;
        let y: Decimal = format!("-4e{e}").parse()?;
        let z = Z::new(x, y);
        let u: Decimal = format!("2e{}", e / 2).parse()?;
        let v: Decimal = format!("-1e{}", e / 2).parse()?;
        assert_eq!(z.sqrt_with(&mut cx)?, Z::new(u, v));
        let norm: Decimal = format!("5e{e}").parse()?;
        assert_eq!(z.ln_with(&mut cx)?.re, cx.ln(&norm));
    }
    let large: Decimal = format!("1e{}", MAX_EXPONENT - 1).parse()?;
    let tiny: Decimal = format!("1e-{}", MAX_EXPONENT - 1).parse()?;
    let z = Z::new(large.clone(), -tiny);
    let root = z.sqrt_with(&mut cx)?;
    assert_eq!(root.re, cx.sqrt(&large));
    assert!(root.im.is_zero() && root.im.is_sign_negative());
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert_eq!(z.ln_with(&mut cx)?.re, cx.ln(&large));
    Ok(())
}

#[test]
fn input_checks_exact_context_and_work_limits() -> Test {
    let mut cx = Context::UNLIMITED;
    for x in [Decimal::INFINITY, Decimal::NAN, Decimal::SNAN] {
        for z in [Z::new(x.clone(), Decimal::ZERO), Z::new(Decimal::ONE, x)] {
            assert_eq!(z.arg_with(&mut cx), Err(ConversionError::NonFinite));
            assert_eq!(z.exp_with(&mut cx), Err(ConversionError::NonFinite));
            assert_eq!(z.ln_with(&mut cx), Err(ConversionError::NonFinite));
            assert_eq!(z.sqrt_with(&mut cx), Err(ConversionError::NonFinite));
        }
    }
    let zero = Z::new(Decimal::ZERO, Decimal::ZERO);
    let one = Z::new(Decimal::ONE, Decimal::ZERO);
    assert_eq!(zero.ln_with(&mut cx), Err(ConversionError::DivisionByZero));
    assert_eq!(zero.exp_with(&mut cx)?, one);
    assert_eq!(one.ln_with(&mut cx)?, zero);
    let z = Z::new(Decimal::from(5), Decimal::from(12));
    assert_eq!(
        z.sqrt_with(&mut cx)?,
        Z::new(Decimal::from(3), Decimal::from(2))
    );
    assert_eq!(cx.status(), Status::EMPTY);
    let z = Z::new(Decimal::ONE, Decimal::ONE);
    assert_eq!(z.sqrt_with(&mut cx), Err(ConversionError::Invalid));
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    for mut cx in [Context::UNLIMITED, Context::new(100_001)?] {
        assert_eq!(z.exp_with(&mut cx), Err(ConversionError::Range));
        assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
        assert_eq!(z.ln_with(&mut cx), Err(ConversionError::Range));
        assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    }
    Ok(())
}
