//! Signed log-gamma on interchange words against directed MPFR.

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
fn directed_mpfr_magnitude_and_gamma_sign() -> Test {
    let mut count = 0;
    for line in include_str!("word_log_gamma.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let input = fields.next().ok_or("base")?;
        let sign = fields.next().ok_or("sign")?.parse::<i8>()?;
        for mode in MODES {
            let (want, mask) = fields
                .next()
                .ok_or("result")?
                .split_once(':')
                .ok_or("status")?;
            let inexact = Status::INEXACT | Status::ROUNDED;
            let flags = match mask {
                "288" => inexact,
                "416" => inexact | Status::OVERFLOW,
                _ => return Err("unexpected fixture status".into()),
            };
            macro_rules! check {
                ($a:ty,$b:ty) => {{
                    let ((x, s), f) = input.parse::<$a>()?.log_gamma_round(mode);
                    let mut cx = InterchangeContext::new(mode);
                    let (y, t) = cx.log_gamma(input.parse::<$b>()?);
                    for pair in [(x.to_string(), s, f), (y.to_string(), t, cx.status())] {
                        assert_eq!(
                            pair,
                            (want.to_string(), sign, flags),
                            "p={p}, {input}, {mode:?}"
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
    assert_eq!(count, 2980);
    Ok(())
}

#[test]
fn signed_poles_and_exact_values() -> Test {
    const UNIT: (Bid64, i8) = Bid64::ONE.log_gamma();
    assert_eq!(UNIT, (Bid64::ZERO, 1));
    let invalid = Status::INVALID_OPERATION;
    let pole = Status::DIVISION_BY_ZERO;
    for (input, output, sign, flags) in [
        ("NaN7", "NaN7", 0, Status::EMPTY),
        ("-sNaN5", "-NaN5", 0, invalid),
        ("-Infinity", "NaN", 0, invalid),
        ("Infinity", "Infinity", 1, Status::EMPTY),
        ("-0.000", "Infinity", -1, pole),
        ("0E+369", "Infinity", 1, pole),
        ("1.0", "0", 1, Status::EMPTY),
        ("2", "0", 1, Status::EMPTY),
        ("-1", "NaN", 0, invalid),
        ("-2.00", "NaN", 0, invalid),
        ("-1E+384", "NaN", 0, invalid),
    ] {
        let x = input.parse::<Bid64>()?;
        let mut cx = InterchangeContext::new(Rounding::Floor);
        cx.traps = pole | invalid;
        let (log, s) = cx.log_gamma(x);
        assert_eq!(
            (log.to_string(), s, cx.status()),
            (output.to_string(), sign, flags),
            "{input}"
        );
        assert_eq!(
            cx.check(),
            if flags == Status::EMPTY {
                Ok(())
            } else {
                Err(flags)
            }
        );
    }
    Ok(())
}

#[test]
fn sign_of_gamma_is_independent_of_sign_of_logarithm() -> Test {
    for (input, negative, sign) in [
        ("1.5", true, 1),
        ("2.5", false, 1),
        ("-0.5", false, -1),
        ("-2.5", true, -1),
        ("-3.5", true, 1),
    ] {
        let (log, s) = input.parse::<Dpd128>()?.log_gamma();
        assert!(log.is_finite() && !log.is_zero());
        assert_eq!((log.is_sign_negative(), s), (negative, sign));
    }
    Ok(())
}

#[test]
fn unresolved_cancellation_returns_no_gamma_sign() -> Test {
    // Γ(x) is extremely close to −1. The log is about −1.3e−70,
    // below the resolution needed to retain 70 significant digits.
    let x = "-2.747682646727412601391488482691499695861639395132355512052299148112539"
        .parse::<Bid256>()?;
    for mode in MODES {
        let ((log, sign), flags) = x.log_gamma_round(mode);
        assert!(log.is_nan());
        assert_eq!(sign, 0);
        assert_eq!(flags, Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
