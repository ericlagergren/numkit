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
    let input = include_str!("certified_logaddexp.txt");
    let mut count = 0;
    for line in input.lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        assert_eq!(fields.next(), Some("logaddexp"));
        let x: Decimal = fields.next().ok_or("missing x")?.parse()?;
        let y: Decimal = fields.next().ok_or("missing y")?.parse()?;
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
            for (a, b) in [(&x, &y), (&y, &x)] {
                let got = cx.logaddexp_certified_with_limit(a, b, 512);
                let flags = cx.clear_status();
                assert_eq!(got.to_string(), number, "{a} {b} {mode:?} {flags:?}");
                assert_eq!(flags, expected, "{a} {b} {mode:?}");
                count += 1;
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 920);
    Ok(())
}

/// The truncated coefficients below lie well away from the 16-digit
/// cuts. libmpdec at 92 digits gives the displayed prefixes of exp(y).
/// The relative error in ln(1+exp(y)) is smaller than exp(y).
#[test]
fn log1p_tails_through_etiny() -> Test {
    for (y, leading) in [
        ("-2e18", "4.985883908610514497757408261E-868588963806503656"),
        (
            "-2302585092994045680",
            "5.558933991263747667406574954E-999999999999999999",
        ),
        (
            "-2302585092994045683",
            "2.767630266754909878401881529E-1000000000000000000",
        ),
        (
            "-2302585092994045684",
            "1.018154275902966088322362649E-1000000000000000000",
        ),
        (
            "-2302585092994045700",
            "1.145781693299010387898377828E-1000000000000000007",
        ),
        (
            "-2302585092994045720",
            "2.361632087667039920768717691E-1000000000000000016",
        ),
        (
            "-2302585092994045722",
            "3.196121474850917829756761076E-1000000000000000017",
        ),
    ] {
        let b: Decimal = y.parse()?;
        let prefix: Decimal = leading.parse()?;
        for mode in MODES {
            let mut cx = Context::new(16)?.with_rounding(mode);
            let expected = cx.round(&prefix);
            let flags = cx.clear_status();
            for a in [Decimal::ZERO, -Decimal::ZERO] {
                let got = cx.logaddexp_certified_with_limit(&a, &b, 128);
                assert!(got.total_cmp(&expected).is_eq(), "{a} {b} {mode:?}: {got}");
                assert_eq!(cx.clear_status(), flags, "{a} {b} {mode:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn remote_positive_displacement() -> Test {
    // At these gaps the nonzero displacement is much smaller than
    // every input quantum. Approach each larger operand from above.
    for remote in ["-3e18", "-9.9e18", "-1e19", "-1e999999999999999999"] {
        let b: Decimal = remote.parse()?;
        for mode in MODES {
            let mut cx = Context::new(3)?.with_exponents(-2, 2)?.with_rounding(mode);
            for (input, proxy) in [
                ("0", "1e-20"),
                ("-0", "1e-20"),
                ("1.245", "1.245000000001"),
                ("-1.245", "-1.244999999999"),
                ("1.25", "1.250000000001"),
                ("-1.25", "-1.249999999999"),
                ("-0.01", "-0.009999999999"),
                ("-0.0001", "-0.0000999999999"),
                ("999.5", "999.5000000001"),
                ("-999.5", "-999.4999999999"),
            ] {
                let a: Decimal = input.parse()?;
                let expected = cx.round(&proxy.parse()?);
                let flags = cx.clear_status();
                let got = cx.logaddexp_certified_with_limit(&b, &a, 96);
                assert!(got.total_cmp(&expected).is_eq(), "{a} {b} {mode:?}: {got}");
                assert_eq!(cx.clear_status(), flags, "{a} {b} {mode:?}");
            }

            // The absolute storage limit lies far below any of the
            // tested output ranges but far above exp(−3·10^18).
            let mut cx = Context::new(16)?.with_rounding(mode);
            let tiny: Decimal = "1e-1000000000009999999".parse()?;
            for a in [tiny.clone(), -tiny] {
                let expected = cx.round(&a);
                let flags = cx.clear_status();
                let got = cx.logaddexp_certified_with_limit(&a, &b, 96);
                assert!(got.total_cmp(&expected).is_eq(), "{a} {b} {mode:?}: {got}");
                assert_eq!(cx.clear_status(), flags, "{a} {b} {mode:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn giant_equal_and_opposite_arguments() -> Test {
    let huge: Decimal = "9e999999999999999999".parse()?;
    for mode in MODES {
        let mut cx = Context::new(6)?.with_rounding(mode);
        for (a, b, proxy) in [
            (&huge, &huge, "9.000000001e999999999999999999"),
            (&huge, &-huge.clone(), "9.000000001e999999999999999999"),
            (
                &-huge.clone(),
                &-huge.clone(),
                "-8.999999999e999999999999999999",
            ),
        ] {
            let expected = cx.round(&proxy.parse()?);
            let flags = cx.clear_status();
            let got = cx.logaddexp_certified(a, b);
            assert!(got.total_cmp(&expected).is_eq(), "{a} {b} {mode:?}: {got}");
            assert_eq!(cx.clear_status(), flags);
        }
    }
    Ok(())
}

#[test]
fn cancellation_retries_and_sticky_status() -> Test {
    let x: Decimal = "-0.6931471805599453094172321214581765680755001343602552541206800094933936219696947156058633269965".parse()?;
    let mut cx = Context::new(16)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|c| c.logaddexp_certified_with_limit(&x, &x, 80)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(
        cx.logaddexp_certified_with_limit(&x, &x, 160).to_string(),
        "-8.131245799851898E-95"
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn specials_and_limits() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-2, 2)?.with_clamp(true);
    for (x, y, answer, flags) in [
        ("Infinity", "-Infinity", "Infinity", Status::EMPTY),
        ("-Infinity", "-Infinity", "-Infinity", Status::EMPTY),
        ("-Infinity", "-0.00", "-0.00", Status::EMPTY),
        (
            "-Infinity",
            "1.23456",
            "1.235",
            Status::INEXACT | Status::ROUNDED,
        ),
        ("-Infinity", "10", "10.0", Status::CLAMPED),
        ("Infinity", "-sNaN8", "-NaN8", Status::INVALID_OPERATION),
        ("-NaN7", "Infinity", "-NaN7", Status::EMPTY),
    ] {
        let (x, y): (Decimal, Decimal) = (x.parse()?, y.parse()?);
        for (a, b) in [(&x, &y), (&y, &x)] {
            assert_eq!(
                cx.logaddexp_certified_with_limit(a, b, 0).to_string(),
                answer
            );
            assert_eq!(cx.clear_status(), flags);
        }
    }
    let x = Decimal::ZERO;
    assert!(cx.logaddexp_certified_with_limit(&x, &x, 3).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut exact = Context::UNLIMITED;
    assert!(exact.logaddexp_certified(&x, &x).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
