//! Positive Airy Ai and its exponentially scaled form.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, MAX_EXPONENT, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfDown,
    Rounding::HalfUp,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::Down,
    Rounding::Up,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_positive_airy_enclosures() -> Test {
    let mut count = 0;
    for row in include_str!("airy_positive.txt").lines() {
        let [x, a, b, c, d]: [&str; 5] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let value: Decimal = x.parse()?;
        for (scaled, l, h) in [(false, a, b), (true, c, d)] {
            if l == "-" {
                continue;
            }
            let lo = l.parse()?;
            let hi = h.parse()?;
            let check = |mut cx: Context| {
                let expected = cx.round(&lo);
                assert_eq!(expected, cx.round(&hi));
                cx.clear_status();
                let result = if scaled {
                    cx.airy_ai_scaled(&value)
                } else {
                    cx.airy_ai(&value)
                };
                assert_eq!(result, expected, "x={x} scaled={scaled} {cx:?}");
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
            };
            for mode in MODES {
                check(Context::new(34)?.with_rounding(mode));
            }
            match x {
                // Even the least asymptotic term is too large here.
                "33" => check(Context::new(160)?),
                "96" => {
                    check(Context::new(512)?);
                    check(Context::new(513)?);
                }
                // The first correction is only about 10^-181 relative.
                "1e120" => {
                    check(Context::new(190)?.with_rounding(Rounding::Floor));
                    check(Context::new(190)?.with_rounding(Rounding::Ceiling));
                }
                _ => (),
            }
            count += 1;
        }
    }
    assert_eq!(count, 25);
    Ok(())
}

#[test]
fn continuity_at_the_change_of_method() -> Test {
    let mut cx = Context::new(24)?;
    let left: Decimal = "31.99999999999999999999".parse()?;
    let middle = Decimal::from(32);
    let right: Decimal = "32.00000000000000000001".parse()?;
    let a = cx.airy_ai(&middle);
    assert!(cx.airy_ai(&left) > a && a > cx.airy_ai(&right));
    let scaled = cx.airy_ai_scaled(&middle);
    assert!(cx.airy_ai_scaled(&left) > scaled && scaled > cx.airy_ai_scaled(&right));
    Ok(())
}

#[test]
fn extreme_inputs_and_underflow_traps() -> Test {
    let huge = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let tiny = Decimal::from_parts(false, 1u8.into(), -MAX_EXPONENT)?;
    for mode in [Rounding::Ceiling, Rounding::Floor] {
        let mut cx = Context::new(34)?.with_rounding(mode);
        assert_eq!(cx.airy_ai_scaled(&tiny), cx.airy_ai(&Decimal::ZERO));
        let y = cx.airy_ai_scaled(&huge);
        assert!(y.is_finite() && y > Decimal::ZERO);
        assert_eq!(y.adjusted(), -250_000_000_000_000_001);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        for x in [&huge, &Decimal::new(1, -13)] {
            let mut c = cx.with_traps(Status::UNDERFLOW);
            let expected = if mode == Rounding::Ceiling {
                c.next_plus(&Decimal::ZERO)
            } else {
                Decimal::ZERO
            };
            assert_eq!(c.airy_ai(x), expected);
            assert_eq!(c.check(), Err(Status::UNDERFLOW));
            assert!(c.status().contains(
                Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED
            ));
        }
    }
    Ok(())
}

#[test]
fn scaled_domain_and_resolved_boundary() -> Test {
    let mut cx = Context::new(16)?;
    for x in [Decimal::ZERO, -Decimal::ZERO, Decimal::INFINITY] {
        assert_eq!(cx.airy_ai_scaled(&x), cx.airy_ai(&x));
    }
    cx.clear_status();
    assert_eq!(
        cx.airy_ai_scaled(&"-NaN17".parse::<Decimal>()?).to_string(),
        "-NaN17"
    );
    assert_eq!(cx.status(), Status::EMPTY);
    for bad in [Decimal::NEG_INFINITY, -Decimal::ONE, "sNaN".parse()?] {
        assert!(cx.airy_ai_scaled(&bad).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let mut exact = Context::UNLIMITED;
    assert!(exact.airy_ai_scaled(&Decimal::from(96)).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    assert!(cx.airy_ai(&Decimal::from(-33)).is_finite());
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert!(cx.airy_ai_scaled(&Decimal::from(-33)).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    // An adjacent decimal 10^(-1100) higher lies across a scaled value of 1/10.
    let hard: Decimal = include_str!("airy_scaled_hard.txt").trim().parse()?;
    let neighbor = &hard + &Decimal::new(1, 1100);
    cx.rounding = Rounding::Floor;
    assert_eq!(cx.airy_ai_scaled(&hard), Decimal::new(1, 1));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let below = cx.next_minus(&Decimal::new(1, 1));
    assert_eq!(cx.airy_ai_scaled(&neighbor), below);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
