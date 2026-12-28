//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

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
    let input = include_str!("certified_shifted_logs.txt");
    let mut count = 0;
    for line in input.lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let op = fields.next().ok_or("missing logarithm")?;
        let f = match op {
            "log2p1" => Context::log2p1_certified_with_limit,
            "log10p1" => Context::log10p1_certified_with_limit,
            _ => return Err("unknown shifted logarithm".into()),
        };
        let x: Decimal = fields.next().ok_or("missing argument")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields
                .next()
                .and_then(|pair| pair.split_once(':'))
                .ok_or("missing result or flags")?;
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
            let got = f(&mut cx, &x, 512);
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{op} {x} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{op} {x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 980);
    Ok(())
}

type Function = fn(&mut Context, &Decimal, usize) -> Decimal;
const TWO: Function = Context::log2p1_certified_with_limit;
const TEN: Function = Context::log10p1_certified_with_limit;

#[test]
fn exact_integer_representation_and_conditions() -> Test {
    for (f, base) in [(TWO, 2u8), (TEN, 10)] {
        for n in 1..=64u32 {
            let m = numkit::BigUint::from(base).pow(n) - 1u8;
            let reciprocal =
                numkit::BigUint::from(10u8).pow(n) - numkit::BigUint::from(10 / base).pow(n);
            for (input, answer) in [
                (format!("{m}.000"), i64::from(n)),
                (format!("-0.{reciprocal}000"), -i64::from(n)),
            ] {
                let x = input.parse()?;
                let value = Decimal::from(answer);
                let mut exact = Context::UNLIMITED;
                assert!(f(&mut exact, &x, 0).total_cmp(&value).is_eq());
                assert_eq!(exact.status(), Status::EMPTY);
                for mode in MODES {
                    for p in [1, 5] {
                        let mut cx = Context::new(p)?
                            .with_exponents(-2, 1)?
                            .with_rounding(mode)
                            .with_clamp(true);
                        let expected = cx.round(&value);
                        let flags = cx.clear_status();
                        let y = f(&mut cx, &x, 0);
                        assert!(
                            y.total_cmp(&expected).is_eq(),
                            "{base} {x} {mode:?} {y} vs {expected}"
                        );
                        assert_eq!(cx.clear_status(), flags);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn power_test_limits() -> Test {
    let mut exact = Context::UNLIMITED;
    let padded = format!("31.{}", "0".repeat(10_000)).parse()?;
    assert_eq!(TWO(&mut exact, &padded, 0), Decimal::from(5));
    let minus = numkit::BigUint::from(10u8).pow(4096) - numkit::BigUint::from(5u8).pow(4096);
    let x = format!("-0.{minus}").parse()?;
    assert_eq!(TWO(&mut exact, &x, 0), Decimal::from(-4096));
    assert_eq!(exact.status(), Status::EMPTY);
    let mut cx = Context::new(16)?;
    let minus = numkit::BigUint::from(10u8).pow(4097) - numkit::BigUint::from(5u8).pow(4097);
    let x = format!("-0.{minus}").parse()?;
    assert!(cx.log2p1_certified(&x).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);

    let nines = "9".repeat(10_000);
    for (s, expected) in [
        (format!("{nines}.00"), 10_000),
        (format!("-0.{nines}00"), -10_000),
    ] {
        assert_eq!(TEN(&mut exact, &s.parse()?, 0), Decimal::from(expected));
        assert_eq!(exact.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn long_prefixes_and_large_powers() -> Test {
    let nines = "9".repeat(9_999);
    let power = numkit::BigUint::from(2u8).pow(1600);
    for (f, input, reference) in [
        (TEN, format!("{nines}8"), "9999.99999999999"),
        (TEN, format!("{nines}0"), "9999.99999999999"),
        (TEN, format!("{nines}9.01"), "10000.00000000001"),
        (TEN, "1e10000".to_string(), "10000.00000000001"),
        (
            TEN,
            "1e999999999999999999".to_string(),
            "999999999999999999.00001",
        ),
        (TWO, power.to_string(), "1600.00000000001"),
    ] {
        let x = input.parse()?;
        let proxy = reference.parse()?;
        for mode in MODES {
            let mut cx = Context::new(5)?.with_rounding(mode);
            let expected = cx.round(&proxy);
            let flags = cx.clear_status();
            assert!(f(&mut cx, &x, 5).total_cmp(&expected).is_eq());
            assert_eq!(cx.clear_status(), flags);
        }
    }
    Ok(())
}

#[test]
fn tiny_signed_inputs_and_pre_rounding_tininess() -> Test {
    let mut cx = Context::new(16)?;
    for (x, binary, decimal) in [
        (
            "1e-999999999999999999",
            "1.442695040888963E-999999999999999999",
            "4.34294481903252E-1000000000000000000",
        ),
        (
            "-1e-999999999999999999",
            "-1.442695040888963E-999999999999999999",
            "-4.34294481903252E-1000000000000000000",
        ),
    ] {
        let value = x.parse()?;
        let inexact = Status::ROUNDED | Status::INEXACT;
        assert_eq!(cx.log2p1_certified(&value).to_string(), binary);
        assert_eq!(cx.clear_status(), inexact);
        assert_eq!(cx.log10p1_certified(&value).to_string(), decimal);
        assert_eq!(
            cx.clear_status(),
            inexact | Status::SUBNORMAL | Status::UNDERFLOW
        );
    }
    Ok(())
}

#[test]
fn ambiguity_and_quiet_retries() -> Test {
    for (f, text, want) in [
        (
            TWO,
            "8.664339756999316367715401518227207100943751679503190676508500118667420649975101068E-71",
            "1.2E-70",
        ),
        (
            TEN,
            "-2.878231366242557105022489318355455259501376860785966220041659876209465347885900720E-70",
            "-1.3E-70",
        ),
    ] {
        let mut cx = Context::new(2)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
        let x = text.parse()?;
        cx.raise(Status::OVERFLOW);
        assert_eq!(
            cx.checked(|c| f(c, &x, 40)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
        assert_eq!(f(&mut cx, &x, 192).to_string(), want);
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        let close = format!("-0.{}8", "9".repeat(200)).parse()?;
        assert!(f(&mut cx, &close, 48).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(f(&mut cx, &close, 256).is_finite());
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn specials_and_budgets() -> Test {
    for f in [TWO, TEN] {
        let mut cx = Context::new(6)?;
        for x in ["0.00", "-0E+3", "Infinity", "-NaN7"] {
            assert_eq!(f(&mut cx, &x.parse()?, 0).to_string(), x);
            assert_eq!(cx.status(), Status::EMPTY);
        }
        for s in ["-sNaN8", "-Infinity", "-1.00000001"] {
            assert!(f(&mut cx, &s.parse()?, 0).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert_eq!(f(&mut cx, &-Decimal::ONE, 0), -Decimal::INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        assert!(f(&mut cx, &Decimal::new(1, 70), 5).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        let mut exact = Context::UNLIMITED;
        assert!(f(&mut exact, &Decimal::new(1, 70), usize::MAX).is_nan());
        assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn long_nonbinary_powers_and_near_pole() -> Test {
    let mut cx = Context::new(16)?;
    let x = "9".repeat(10_000).parse()?;
    // 1+x=10^10000. It cannot be a binary power.
    assert_eq!(TWO(&mut cx, &x, 64).to_string(), "33219.28094887362");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let huge = "1e999999999999999999".parse()?;
    assert_eq!(TWO(&mut cx, &huge, 64).to_string(), "3.321928094887362E+18");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let close = format!("-0.{}8", "9".repeat(9_999)).parse()?;
    for f in [TWO, TEN] {
        assert!(f(&mut cx, &close, 64).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
