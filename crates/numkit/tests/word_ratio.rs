//! Rational powers on BID and DPD words.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, InterchangeContext,
    Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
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
fn directed_mpfr_roots_and_integer_powers() -> Test {
    let mut count = 0;
    for line in include_str!("word_ratio.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let input = fields.next().ok_or("base")?;
        let m = fields.next().ok_or("numerator")?.parse::<i32>()?;
        let n = fields.next().ok_or("denominator")?.parse::<u32>()?;
        for mode in MODES {
            let (want, mask) = fields
                .next()
                .ok_or("result")?
                .split_once(':')
                .ok_or("status")?;
            let inexact = Status::INEXACT | Status::ROUNDED;
            let flags = match mask {
                "1824" => inexact | Status::UNDERFLOW | Status::SUBNORMAL,
                "1825" => inexact | Status::UNDERFLOW | Status::SUBNORMAL | Status::CLAMPED,
                "288" => inexact,
                "416" => inexact | Status::OVERFLOW,
                _ => return Err("unexpected fixture status".into()),
            };
            macro_rules! check {
                ($a:ty,$b:ty) => {{
                    let (x, f) = input.parse::<$a>()?.pow_ratio_round(m, n, mode);
                    let mut cx = InterchangeContext::new(mode);
                    let y = cx.pow_ratio(input.parse::<$b>()?, m, n);
                    for pair in [(x.to_string(), f), (y.to_string(), cx.status())] {
                        assert_eq!(
                            pair,
                            (want.to_string(), flags),
                            "p={p}, {input}, {m}/{n}, {mode:?}"
                        );
                        count += 1;
                    }
                }};
            }
            match p {
                7 => check!(Bid32, Dpd32),
                16 => check!(Bid64, Dpd64),
                25 => check!(Bid96, Dpd96),
                34 => check!(Bid128, Dpd128),
                70 => check!(Bid256, Dpd256),
                _ => return Err("unexpected precision".into()),
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 2000);
    Ok(())
}

#[test]
fn reduced_fraction_and_preferred_exponent() -> Test {
    const UNIT: Bid32 = Bid32::ONE.pow_ratio(i32::MIN, u32::MAX);
    assert_eq!(UNIT, Bid32::ONE);
    for (x, m, n, expected, status) in [
        ("-8.0000", 4, 6, "4.000", Status::EMPTY),
        ("-8.0000", -4, 6, "0.25", Status::EMPTY),
        ("-8", 2, 6, "-2", Status::EMPTY),
        ("-8", i32::MIN, 1 << 31, "-0.125", Status::EMPTY),
        ("-8", 2, 4, "NaN", Status::INVALID_OPERATION),
        ("-8", 0, 2, "1", Status::EMPTY),
        ("-1.00000", i32::MAX, 1, "-1.000000", Status::ROUNDED),
        ("1.00000", i32::MIN, 1, "1", Status::EMPTY),
        ("1.00000", i32::MAX, u32::MAX, "1.000", Status::EMPTY),
        (
            "1E+30",
            10,
            3,
            "Infinity",
            Status::OVERFLOW | Status::ROUNDED | Status::INEXACT,
        ),
        ("1E+30", 3, 1, "1E+90", Status::EMPTY),
        ("1E+32", 3, 1, "1.000000E+96", Status::CLAMPED),
        ("1E-30", 10, 3, "1E-100", Status::SUBNORMAL),
        ("-0.00", 2, 6, "-0.0", Status::EMPTY),
        ("-0.00", 4, 6, "0.00", Status::EMPTY),
        ("-0.00", 3, 2, "-0.000", Status::EMPTY),
        ("-0.00", i32::MAX, 1, "-0E-101", Status::CLAMPED),
        ("-0E+50", 4, 1, "0E+90", Status::CLAMPED),
        ("-0", -2, 6, "-Infinity", Status::DIVISION_BY_ZERO),
        ("-0", -4, 6, "Infinity", Status::DIVISION_BY_ZERO),
        ("0", 0, 3, "NaN", Status::INVALID_OPERATION),
        ("1", 1, 0, "NaN", Status::INVALID_OPERATION),
        ("-Infinity", 0, 2, "1", Status::EMPTY),
        ("-Infinity", 4, 6, "Infinity", Status::EMPTY),
        ("-Infinity", 10, 6, "-Infinity", Status::EMPTY),
        ("-Infinity", -3, 5, "-0E-101", Status::CLAMPED),
        ("-Infinity", 2, 4, "NaN", Status::INVALID_OPERATION),
        ("NaN7", 0, 0, "NaN7", Status::EMPTY),
        ("sNaN7", 0, 0, "NaN7", Status::INVALID_OPERATION),
    ] {
        let (z, flags) = x
            .parse::<Bid32>()?
            .pow_ratio_round(m, n, Rounding::HalfEven);
        assert_eq!(
            (z.to_string(), flags),
            (expected.to_string(), status),
            "{x}^({m}/{n})"
        );
    }
    Ok(())
}

#[test]
fn exact_midpoints() -> Test {
    // 2.25^3 = 11.390625 and (-2)^-11 = -0.00048828125.
    // Both exact answers end halfway above an even retained digit 2.
    for (base, m, n, lower) in [("5.0625", 3, 2, "11.39062"), ("-8", -11, 3, "0.0004882812")] {
        let x = base.parse::<Dpd32>()?;
        let lo = lower.parse::<Dpd32>()?;
        let neg = x.is_sign_negative();
        for mode in MODES {
            let increment = match mode {
                Rounding::HalfUp | Rounding::Up => true,
                Rounding::HalfCeiling | Rounding::Ceiling => !neg,
                Rounding::HalfFloor | Rounding::Floor => neg,
                _ => false,
            };
            let y = if increment { lo.next_up() } else { lo };
            let expected = if neg { -y } else { y };
            let (z, f) = x.pow_ratio_round(m, n, mode);
            assert_eq!(z.to_bits(), expected.to_bits(), "{x} {mode:?}");
            assert_eq!(f, Status::ROUNDED | Status::INEXACT);
        }
    }
    Ok(())
}

#[test]
fn extreme_magnitude_and_power() {
    let tiny = Dpd256::MIN_POSITIVE_SUBNORMAL;
    let high = Dpd256::MAX;
    let rounded = Status::ROUNDED | Status::INEXACT;
    for mode in MODES {
        let up = !matches!(
            mode,
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
        );
        let toward = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        for (x, m) in [(high, i32::MAX), (tiny, i32::MIN)] {
            assert_eq!(
                x.pow_ratio_round(m, 3, mode),
                (
                    if up { Dpd256::INFINITY } else { high },
                    rounded | Status::OVERFLOW
                )
            );
        }
        for (x, m) in [(tiny, i32::MAX), (high, i32::MIN)] {
            let (z, flags) = x.pow_ratio_round(m, 3, mode);
            let under = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
            if toward {
                assert_eq!((z, flags), (tiny, under));
            } else {
                assert!(z.is_zero() && !z.is_sign_negative());
                assert_eq!(flags, under | Status::CLAMPED);
            }
        }
    }
}

#[cfg(feature = "alloc")]
#[test]
fn context_integer_certificates() -> Test {
    use numkit::{Context, Decimal};

    for input in [
        "-0.00", "-8.0000", "0.5", "-3.375", "5.0625", "0.12500", "1E+27", "9.99E-32", "5E-101",
        "7.01",
    ] {
        let x: Bid32 = input.parse()?;
        for (m, n) in [
            (3, 2),
            (4, 6),
            (-2, 3),
            (-11, 3),
            (12, 7),
            (-7, 5),
            (21, 1),
            (157, 3),
            (517, 1),
        ] {
            for mode in MODES {
                let mut cx = Context::DECIMAL32.with_rounding(mode);
                let want = cx.pow_ratio(&Decimal::from(x), m, n);
                let (z, f) = x.pow_ratio_round(m, n, mode);
                assert_eq!(
                    (z.to_string(), f),
                    (want.to_string(), cx.status()),
                    "{x} ^ ({m}/{n}) {mode:?}"
                );
            }
        }
    }
    Ok(())
}
