//! Digamma on interchange words against directed MPFR.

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
fn directed_digits_and_range_flags() -> Test {
    let mut count = 0;
    for line in include_str!("word_digamma.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let input = fields.next().ok_or("base")?;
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
                    let (x, f) = input.parse::<$a>()?.digamma_round(mode);
                    let mut cx = InterchangeContext::new(mode);
                    let y = cx.digamma(input.parse::<$b>()?);
                    for pair in [(x.to_string(), f), (y.to_string(), cx.status())] {
                        assert_eq!(pair, (want.to_string(), flags), "p={p}, {input}, {mode:?}");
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
    assert_eq!(count, 5780);
    Ok(())
}

#[test]
fn signed_poles_and_nonfinite_values() -> Test {
    const POLE: Bid64 = Bid64::ZERO.digamma();
    assert_eq!(POLE, Bid64::NEG_INFINITY);
    let invalid = Status::INVALID_OPERATION;
    let pole = Status::DIVISION_BY_ZERO;
    for (input, output, flags) in [
        ("NaN7", "NaN7", Status::EMPTY),
        ("-sNaN5", "-NaN5", invalid),
        ("-Infinity", "NaN", invalid),
        ("Infinity", "Infinity", Status::EMPTY),
        ("-0.000", "Infinity", pole),
        ("0E+369", "-Infinity", pole),
        ("-1", "NaN", invalid),
        ("-2.00", "NaN", invalid),
        ("-1E+384", "NaN", invalid),
    ] {
        let x = input.parse::<Bid64>()?;
        let mut cx = InterchangeContext::new(Rounding::Floor);
        cx.traps = pole | invalid;
        let value = cx.digamma(x);
        assert_eq!(
            (value.to_string(), cx.status()),
            (output.to_string(), flags),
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
fn unresolved_cancellation_at_a_digamma_zero() -> Test {
    // The 70-digit input lies within 10^-69 of the positive zero.
    let x = "1.461632144968362341262659542325721328468196204006446351295988408598787"
        .parse::<Bid256>()?;
    for mode in MODES {
        let (psi, flags) = x.digamma_round(mode);
        assert!(psi.is_nan());
        assert_eq!(flags, Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
