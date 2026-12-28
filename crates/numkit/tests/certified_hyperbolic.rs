//! Independent bounds, directed overflow, saturation and cancellation.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type Operation = fn(&mut Context, &Decimal, usize) -> Decimal;
const SINH: Operation = Context::sinh_certified_with_limit;
const COSH: Operation = Context::cosh_certified_with_limit;
const TANH: Operation = Context::tanh_certified_with_limit;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for row in include_str!("certified_hyperbolic.txt").lines() {
        let mut fields = row.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let name = fields.next().unwrap();
        let f = match name {
            "sinh" => Context::sinh_certified,
            "cosh" => Context::cosh_certified,
            "tanh" => Context::tanh_certified,
            _ => return Err("unknown operation".into()),
        };
        let x: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields.next().unwrap().split_once(':').unwrap();
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            let y = f(&mut cx, &x);
            assert_eq!(y.to_string(), number, "{name}({x}) {mode:?}");
            assert_eq!(cx.clear_status(), expected, "{name}({x}) {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 2220);
    Ok(())
}

#[test]
fn exact_specials_and_limits() -> Test {
    for (f, zero, inf, positive, flags) in [
        (SINH, "-0.00", "-Infinity", "Infinity", Status::EMPTY),
        (COSH, "1.00", "Infinity", "Infinity", Status::EMPTY),
        (TANH, "-0.00", "-1.00", "1.00", Status::CLAMPED),
    ] {
        let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
        assert_eq!(f(&mut cx, &-Decimal::ZERO, 0).to_string(), zero);
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        assert_eq!(f(&mut cx, &-Decimal::INFINITY, 0).to_string(), inf);
        assert_eq!(cx.clear_status(), flags);
        assert_eq!(f(&mut cx, &Decimal::INFINITY, 0).to_string(), positive);
        assert_eq!(cx.clear_status(), flags);
        assert_eq!(f(&mut cx, &"-NaN7".parse()?, 0).to_string(), "-NaN7");
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(f(&mut cx, &"sNaN9".parse()?, 0).to_string(), "NaN9");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        for x in ["1e-500", "1", "1e500"] {
            assert!(f(&mut cx, &x.parse()?, 3).is_nan());
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
        for mut c in [Context::UNLIMITED, Context::new(100_001)?] {
            assert!(f(&mut c, &Decimal::ONE, usize::MAX).is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn refine_or_exhaust() -> Test {
    // Immediately below the positive inverse images of 1.245.
    for (f, text) in [
        (
            SINH,
            "1.04446572408320114627032743885987793724430069075964427522811107863751611762483026500237138",
        ),
        (
            COSH,
            "0.686443110171887924255600479900855034663915884841278220349632744537070359103862971496754909",
        ),
    ] {
        let x = text.parse()?;
        let mut cx = Context::new(3)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        for _ in 0..2 {
            assert_eq!(
                cx.checked(|c| f(c, &x, 40)),
                Err(Status::INSUFFICIENT_STORAGE)
            );
        }
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
        assert_eq!(f(&mut cx, &x, 150), Decimal::new(124, 2));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn tiny_corrections() -> Test {
    let inexact = Status::ROUNDED | Status::INEXACT;
    for (mode, s, c) in [
        (Rounding::Floor, "-1.001E-999999999999999990", "1.000"),
        (Rounding::Ceiling, "-1.000E-999999999999999990", "1.001"),
    ] {
        let mut cx = Context::new(4)?.with_rounding(mode);
        let x = "-1e-999999999999999990".parse()?;
        assert_eq!(SINH(&mut cx, &x, 4).to_string(), s);
        assert_eq!(cx.clear_status(), inexact);
        assert_eq!(COSH(&mut cx, &x, 4).to_string(), c);
        assert_eq!(cx.clear_status(), inexact);
    }

    // The cubic term is about 2.08 ulps. Neither a tiny sticky bit nor
    // subtracting two exponentials rounded to 50 digits is sufficient.
    let mut cx = Context::new(50)?;
    let x = Decimal::new(5, 25);
    assert!(SINH(&mut cx, &x, 50).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let expected = format!("5.{}2E-25", "0".repeat(48));
    assert_eq!(SINH(&mut cx, &x, 200).to_string(), expected);
    assert_eq!(cx.clear_status(), inexact);
    Ok(())
}

#[test]
fn finite_after_halving() -> Test {
    let mut cx = Context::new(6)?.with_exponents(-1, 2)?;
    let x = Decimal::from(7);
    assert!(cx.exp_certified(&x).is_infinite());
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    assert_eq!(cx.sinh_certified(&x).to_string(), "548.316");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.cosh_certified(&x).to_string(), "548.317");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn huge_exponent_gaps() -> Test {
    let overflow = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    for (f, odd) in [(SINH, true), (COSH, false)] {
        let mut cx = Context::new(16)?;
        let finite = f(&mut cx, &Decimal::new(1, -18), 96);
        assert_eq!(finite.adjusted(), 434294481903251827);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        // Include very wide intermediate enclosures. Both an unresolved
        // result and a certified overflow must keep all working flags out.
        for x in [Decimal::new(299, -16), Decimal::new(-299, -16)] {
            for w in 1..=32 {
                let mut narrow = Context::new(1)?;
                let z = f(&mut narrow, &x, w);
                if z.is_nan() {
                    assert!(w < 32);
                    assert_eq!(narrow.clear_status(), Status::INSUFFICIENT_STORAGE);
                } else {
                    assert!(z.is_infinite());
                    assert_eq!(z.is_sign_negative(), odd && x.is_sign_negative());
                    assert_eq!(narrow.clear_status(), overflow);
                }
            }
        }
    }
    let large = "-1e999999999999999999".parse()?;
    for (mode, s, c) in [
        (Rounding::Floor, "-Infinity", "9.99E+8"),
        (Rounding::Ceiling, "-9.99E+8", "Infinity"),
    ] {
        let mut cx = Context::new(3)?.with_exponents(-8, 8)?.with_rounding(mode);
        assert_eq!(SINH(&mut cx, &large, 3).to_string(), s);
        assert_eq!(cx.clear_status(), overflow);
        assert_eq!(COSH(&mut cx, &large, 3).to_string(), c);
        assert_eq!(cx.clear_status(), overflow);
    }
    Ok(())
}

#[test]
fn tangent_saturation_from_inside() -> Test {
    // With emin=0, every nonzero finite tangent is tiny before rounding.
    let tiny = Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED;
    for (mode, pos, neg) in [
        (Rounding::Floor, "0.99", "-1.00"),
        (Rounding::Ceiling, "1.00", "-0.99"),
        (Rounding::ZeroFiveUp, "0.99", "-0.99"),
        (Rounding::HalfEven, "1.00", "-1.00"),
    ] {
        let mut cx = Context::new(3)?.with_exponents(0, 2)?.with_rounding(mode);
        for magnitude in ["7.5", "1e999999999999999999"] {
            let x: Decimal = magnitude.parse()?;
            assert_eq!(TANH(&mut cx, &x, 3).to_string(), pos);
            assert_eq!(cx.clear_status(), tiny);
            assert_eq!(TANH(&mut cx, &-x, 3).to_string(), neg);
            assert_eq!(cx.clear_status(), tiny);
        }
    }
    Ok(())
}

#[test]
fn tangent_tiny_arguments_and_cancellation() -> Test {
    let inexact = Status::INEXACT | Status::ROUNDED;
    for (mode, pos, neg) in [
        (Rounding::Floor, "9.99E-21", "-1.00E-20"),
        (Rounding::Ceiling, "1.00E-20", "-9.99E-21"),
        (Rounding::ZeroFiveUp, "9.99E-21", "-9.99E-21"),
    ] {
        let mut cx = Context::new(3)?.with_rounding(mode);
        let x = Decimal::new(1, 20);
        assert_eq!(TANH(&mut cx, &x, 3).to_string(), pos);
        assert_eq!(cx.clear_status(), inexact);
        assert_eq!(TANH(&mut cx, &-x, 3).to_string(), neg);
        assert_eq!(cx.clear_status(), inexact);
    }

    // The cubic correction subtracts about 4.17 ulps here.
    let mut cx = Context::new(50)?;
    let x = Decimal::new(5, 25);
    assert!(TANH(&mut cx, &x, 50).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let expected = format!("4.{}6E-25", "9".repeat(48));
    assert_eq!(TANH(&mut cx, &x, 200).to_string(), expected);
    assert_eq!(cx.clear_status(), inexact);
    Ok(())
}

#[test]
fn tangent_refinement_and_flags() -> Test {
    let x = "0.125149309836731915984425448539871358887328365758866726463755779938253558587503790460149213".parse()?;
    let mut cx = Context::new(3)?.with_traps(Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::CLAMPED);
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| TANH(c, &x, 40)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    assert_eq!(
        cx.clear_status(),
        Status::CLAMPED | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(TANH(&mut cx, &x, 150), Decimal::new(124, 3));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
