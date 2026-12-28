//! Directed MPFR witnesses, singularities and limits of the decimal grid.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, MAX_EXPONENT, MAX_PRECISION, Rounding, Status};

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

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr() -> Test {
    let mut counts = [0; 3];
    for line in include_str!("certified_inverse_hyperbolic.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let op = fields.next().unwrap();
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
            let (i, got) = match op {
                "asinh" => (0, cx.asinh_certified(&x)),
                "acosh" => (1, cx.acosh_certified(&x)),
                "atanh" => (2, cx.atanh_certified(&x)),
                _ => return Err("unexpected operation".into()),
            };
            assert_eq!(got.to_string(), number, "{op}({x}) {mode:?}");
            assert_eq!(cx.clear_status(), expected, "{op}({x}) {mode:?}");
            counts[i] += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(counts, [740, 260, 580]);
    Ok(())
}

#[test]
fn exact_and_special() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for op in [
        Context::asinh_certified_with_limit,
        Context::atanh_certified_with_limit,
    ] {
        for (arg, exp, flags) in [
            ("-0.000", -3, Status::EMPTY),
            ("-0e-1234", -4, Status::CLAMPED),
            ("0e1234", -2, Status::CLAMPED),
        ] {
            let x: Decimal = arg.parse()?;
            let y = op(&mut cx, &x, 0);
            assert!(y.is_zero());
            assert_eq!(y.is_sign_negative(), x.is_sign_negative());
            assert_eq!(y.exponent(), exp);
            assert_eq!(cx.clear_status(), flags);
        }
    }
    let zero = cx.acosh_certified_with_limit(&"1.000".parse()?, 0);
    assert!(zero.is_zero() && !zero.is_sign_negative());
    assert_eq!(zero.exponent(), -2);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    for neg in [false, true] {
        let inf = Decimal::INFINITY.with_sign(neg);
        let unit = Decimal::ONE.with_sign(neg);
        assert_eq!(cx.asinh_certified_with_limit(&inf, 0), inf);
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(cx.atanh_certified_with_limit(&unit, 0), inf);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        assert!(cx.atanh_certified_with_limit(&inf, 0).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(
        cx.acosh_certified_with_limit(&Decimal::INFINITY, 0),
        Decimal::INFINITY
    );
    assert_eq!(cx.status(), Status::EMPTY);
    for arg in ["-Infinity", "-1", "-0", "0.9"] {
        assert!(cx.acosh_certified_with_limit(&arg.parse()?, 0).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for op in [
        Context::asinh_certified_with_limit,
        Context::acosh_certified_with_limit,
        Context::atanh_certified_with_limit,
    ] {
        assert_eq!(op(&mut cx, &"-NaN7".parse()?, 0).to_string(), "-NaN7");
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(op(&mut cx, &"sNaN8".parse()?, 0).to_string(), "NaN8");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn boundary_retries() -> Test {
    let mut cx = Context::new(16)?.with_traps(Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    let above: Decimal = format!("1.{}1", "0".repeat(299)).parse()?;
    let below: Decimal = format!("0.{}", "9".repeat(300)).parse()?;
    assert!(cx.acosh_certified_with_limit(&below, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.atanh_certified_with_limit(&above, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|c| c.acosh_certified_with_limit(&above, 64)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::INSUFFICIENT_STORAGE | Status::OVERFLOW
    );
    // acosh(1+ε) ~ √(2ε), atanh(1−ε) ~ ln(2/ε)/2.
    assert_eq!(
        cx.acosh_certified_with_limit(&above, 512),
        "1.414213562373095e-150".parse()?
    );
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    for neg in [false, true] {
        let x = below.clone().with_sign(neg);
        assert!(cx.atanh_certified_with_limit(&x, 64).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        let expected = "345.7343375393868".parse::<Decimal>()?.with_sign(neg);
        assert_eq!(cx.atanh_certified_with_limit(&x, 512), expected);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn largest_stored_exponent() -> Test {
    // For u > 10^100 the difference from ln(2u) is below 10^-199.
    // Independent libmpdec at 130 digits on e ln(10) + ln(2m).
    let exponent = MAX_EXPONENT + MAX_PRECISION as i64;
    for (m, reference) in [
        (
            9u64,
            "2302585093017071535.535718576426663130337676271323647760688995392104887070243768982133580328621518439509961398559990493249806143061",
        ),
        (
            123_456_789,
            "2302585093017071551.969895765258461780741119145441800561107696117479790141959470259950809209440652283418846309122829011152342613695",
        ),
    ] {
        let x = Decimal::from_parts(false, m.into(), exponent)?;
        let reference: Decimal = reference.parse()?;
        for p in [1, 16, 34, 80] {
            for mode in MODES {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let want = cx.round(&reference);
                let flags = cx.clear_status();
                assert!(cx.acosh_certified(&x).total_cmp(&want).is_eq());
                assert_eq!(cx.clear_status(), flags);
                assert!(cx.asinh_certified(&x).total_cmp(&want).is_eq());
                assert_eq!(cx.clear_status(), flags);
                let want = cx.round(&-&reference);
                let flags = cx.clear_status();
                assert!(cx.asinh_certified(&-&x).total_cmp(&want).is_eq());
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn extreme_tiny_inputs() -> Test {
    let stored = -MAX_EXPONENT - MAX_PRECISION as i64;
    let etiny = -MAX_EXPONENT - 15;
    let tiny = Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED;
    for neg in [false, true] {
        let x = Decimal::from_parts(neg, 1u8.into(), stored)?;
        let unit = Decimal::from_parts(neg, 1u8.into(), etiny)?;
        for mode in MODES {
            let mut cx = Context::DEFAULT.with_rounding(mode);
            let up = mode == Rounding::Up
                || (mode == Rounding::Floor && neg)
                || (mode == Rounding::Ceiling && !neg);
            let away = up || mode == Rounding::ZeroFiveUp;
            for op in [
                Context::asinh_certified_with_limit,
                Context::atanh_certified_with_limit,
            ] {
                let z = op(&mut cx, &x, 16);
                assert_eq!(z.is_sign_negative(), neg);
                assert_eq!(z.exponent(), etiny);
                assert_eq!(z.mantissa(), Some(u128::from(away)));
                assert_eq!(
                    cx.clear_status(),
                    if away { tiny } else { tiny | Status::CLAMPED }
                );
            }
            // asinh is just below one quantum, atanh just above it.
            let down =
                !away && matches!(mode, Rounding::Down | Rounding::Floor | Rounding::Ceiling);
            let a = cx.asinh_certified_with_limit(&unit, 16);
            assert_eq!(a.mantissa(), Some(u128::from(!down)));
            assert_eq!(
                cx.clear_status(),
                if down { tiny | Status::CLAMPED } else { tiny }
            );
            let t = cx.atanh_certified_with_limit(&unit, 16);
            assert_eq!(t.mantissa(), Some(1 + u128::from(up)));
            assert_eq!(cx.clear_status(), tiny);
        }
    }
    Ok(())
}

#[test]
fn long_tails_may_cross_a_midpoint() -> Test {
    let above: Decimal = format!("1.234565{}1e-20", "0".repeat(10_000)).parse()?;
    let below: Decimal = format!("1.234564{}e-20", "9".repeat(10_000)).parse()?;
    let mut cx = Context::new(6)?;
    for neg in [false, true] {
        let x = above.clone().with_sign(neg);
        let y = below.clone().with_sign(neg);
        let lower = Decimal::new(123456, 25).with_sign(neg);
        let upper = Decimal::new(123457, 25).with_sign(neg);
        assert_eq!(cx.asinh_certified_with_limit(&x, 128), lower);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(cx.atanh_certified_with_limit(&y, 128), upper);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn work_limits() -> Test {
    type Operation = fn(&mut Context, &Decimal, usize) -> Decimal;
    for (op, x) in [
        (
            Context::asinh_certified_with_limit as Operation,
            Decimal::new(1, 200),
        ),
        (Context::acosh_certified_with_limit, Decimal::from(2)),
        (Context::atanh_certified_with_limit, Decimal::new(1, 200)),
    ] {
        for mut cx in [Context::UNLIMITED, Context::new(100_001)?] {
            assert!(op(&mut cx, &x, usize::MAX).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
        let mut cx = Context::new(3)?;
        assert!(op(&mut cx, &x, 2).is_nan());
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
