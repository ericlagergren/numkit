//! Rounding to a multiple without rounding the selected multiple again.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, InterchangeContext,
    Rounding, Status,
};
#[cfg(feature = "alloc")]
use numkit::{Context, Decimal};

#[test]
fn both_encodings_at_every_width() {
    macro_rules! check {
        ($x:ident, $step:ident) => {{
            let half = Rounding::HalfEven;
            let step: $step = "0.05".parse().unwrap();
            for (input, expected) in [
                ("1.025", "1.00"),
                ("1.075", "1.10"),
                ("-1.025", "-1.00"),
                ("-1.075", "-1.10"),
                ("-0.01", "-0.00"),
            ] {
                let x: $x = input.parse().unwrap();
                let (z, flags): ($x, _) = x.round_to_increment_round(step, half);
                assert_eq!(z.to_string(), expected);
                assert_eq!(flags, Status::ROUNDED | Status::INEXACT);
            }

            let (exact, flags) = $x::ONE.round_to_increment_round(step, half);
            assert_eq!(exact.to_string(), "1.00");
            assert_eq!(flags, Status::EMPTY);
            let x: $x = "1.000".parse().unwrap();
            let (exact, flags) = x.round_to_increment_round(step, half);
            assert_eq!(exact.to_string(), "1.00");
            assert_eq!(flags, Status::ROUNDED);

            // The step count spans the whole exponent range. Only a
            // divisible value can have an exactly representable result.
            let least = $step::MIN_POSITIVE_SUBNORMAL;
            let (z, flags) = $x::MAX.round_to_increment_round(least, half);
            assert_eq!(z.to_bits(), $x::MAX.to_bits());
            assert_eq!(flags, Status::ROUNDED);
            let three = least + least + least;
            let (z, flags) = $x::ONE.round_to_increment_round(three, half);
            assert!(z.is_nan());
            assert_eq!(flags, Status::INVALID_OPERATION);

            let small = $x::MIN_POSITIVE_SUBNORMAL;
            let (z, flags) = small.round_to_increment_round(least, half);
            assert_eq!(z, small);
            assert_eq!(flags, Status::SUBNORMAL);
            let (z, flags) = small.round_to_increment_round(three, Rounding::Up);
            assert_eq!(z, small + small + small);
            assert_eq!(flags, Status::SUBNORMAL | Status::ROUNDED | Status::INEXACT);
            let (z, flags) = (-small).round_to_increment_round($step::MAX, half);
            assert!(z.is_zero() && z.is_sign_negative());
            assert_eq!(z.exponent(), $step::MAX.exponent());
            assert_eq!(flags, Status::ROUNDED | Status::INEXACT);

            let (z, flags) = $x::MAX.round_to_increment_round($step::MAX, half);
            assert_eq!(z, $x::MAX);
            assert_eq!(flags, Status::EMPTY);
        }};
    }
    check!(Bid32, Dpd32);
    check!(Dpd32, Bid32);
    check!(Bid64, Dpd64);
    check!(Dpd64, Bid64);
    check!(Bid96, Dpd96);
    check!(Dpd96, Bid96);
    check!(Bid128, Dpd128);
    check!(Dpd128, Bid128);
    check!(Bid256, Dpd256);
    check!(Dpd256, Bid256);
}

#[test]
fn diagnostics_and_nested_traps() {
    let mut ctx = InterchangeContext::new(Rounding::Up);
    ctx.traps = Status::INVALID_OPERATION;
    for step in [Dpd32::ZERO, -Dpd32::ZERO, -Dpd32::ONE, Dpd32::INFINITY] {
        assert!(ctx.round_to_increment(Bid32::ONE, step).is_nan());
        assert_eq!(ctx.status(), Status::INVALID_OPERATION);
        assert_eq!(
            ctx.checked(|c| c.round_to_increment(Bid32::ZERO, step)),
            Err(Status::INVALID_OPERATION)
        );
    }
    ctx.clear_status();
    let q: Bid32 = "-NaN7".parse().unwrap();
    let s: Dpd32 = "sNaN9".parse().unwrap();
    assert_eq!(ctx.round_to_increment(q, Dpd32::ONE).to_string(), "-NaN7");
    assert_eq!(ctx.status(), Status::EMPTY);
    assert_eq!(ctx.round_to_increment(q, s).to_string(), "NaN9");
    assert_eq!(ctx.clear_status(), Status::INVALID_OPERATION);
    assert!(ctx.round_to_increment(Bid32::INFINITY, Dpd32::ONE).is_nan());
    assert_eq!(ctx.clear_status(), Status::INVALID_OPERATION);

    // The nearest larger multiple of 2E+90 is 1E+97, beyond decimal32.
    let step: Dpd32 = "2E+90".parse().unwrap();
    assert!(ctx.round_to_increment(Bid32::MAX, step).is_nan());
    assert_eq!(ctx.clear_status(), Status::INVALID_OPERATION);
    // The next multiple fits the exponent range but needs eight digits.
    let x: Bid32 = "9999998".parse().unwrap();
    let step: Dpd32 = "0.6".parse().unwrap();
    assert!(ctx.round_to_increment(x, step).is_nan());
    assert_eq!(ctx.clear_status(), Status::INVALID_OPERATION);
}

#[cfg(feature = "alloc")]
#[test]
fn context_and_words_agree() {
    for mode in [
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
    ] {
        let mut ctx = Context::DECIMAL32.with_rounding(mode);
        for amount in [
            "0",
            "-0.000",
            "1.025",
            "-1.075",
            "31",
            "9999999",
            "9.999999E+96",
            "-2E-101",
        ] {
            for unit in ["0.05", "0.25", "2.5", "5", "3E-101", "1E-101", "7E+90"] {
                let a: Bid32 = amount.parse().unwrap();
                let b: Dpd32 = unit.parse().unwrap();
                let (word, flags) = a.round_to_increment_round(b, mode);
                let x: Decimal = amount.parse().unwrap();
                let step: Decimal = unit.parse().unwrap();
                let z = ctx.round_to_increment(&x, &step);
                assert_eq!(z.to_string(), word.to_string(), "{amount} {unit} {mode:?}");
                assert_eq!(ctx.clear_status(), flags, "{amount} {unit} {mode:?}");
            }
        }
    }
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_precision_and_exponent_limits() {
    let mut ctx = Context::new(4).unwrap();
    let x: Decimal = "1E+999999999999999999".parse().unwrap();
    let tiny: Decimal = "1E-999999999999999999".parse().unwrap();
    let z = ctx.round_to_increment(&x, &tiny);
    assert_eq!(z, x);
    assert_eq!(z.precision(), 4);
    assert_eq!(ctx.clear_status(), Status::ROUNDED);
    let third = &tiny * &Decimal::from(3);
    assert!(ctx.round_to_increment(&x, &third).is_nan());
    assert_eq!(ctx.clear_status(), Status::INVALID_OPERATION);
    let z = ctx.round_to_increment(&tiny, &x);
    assert!(z.is_zero());
    assert_eq!(z.exponent(), x.exponent());
    assert_eq!(ctx.clear_status(), Status::ROUNDED | Status::INEXACT);

    // These coefficients exceed every interchange format.
    let step: Decimal = format!("1{}1", "0".repeat(100)).parse().unwrap();
    let value = &step * &Decimal::new(75, 1);
    let mut ctx = Context::new(120).unwrap();
    let z = ctx.round_to_increment(&value, &step);
    assert_eq!(z, &step * &Decimal::from(8));
    assert_eq!(ctx.clear_status(), Status::ROUNDED | Status::INEXACT);

    let mut ctx = Context::new(3)
        .unwrap()
        .with_exponents(-2, 2)
        .unwrap()
        .with_clamp(true);
    let hundred: Decimal = "1E+2".parse().unwrap();
    let z = ctx.round_to_increment(&hundred, &hundred);
    assert_eq!(z.to_string(), "100");
    assert_eq!(ctx.clear_status(), Status::CLAMPED);
    let below = Decimal::new(1, 5);
    assert!(ctx.round_to_increment(&below, &below).is_nan());
    assert_eq!(ctx.clear_status(), Status::INVALID_OPERATION);
    ctx.traps = Status::INEXACT;
    for _ in 0..2 {
        assert_eq!(
            ctx.checked(|c| c.round_to_increment(&Decimal::ONE, &hundred)),
            Err(Status::INEXACT)
        );
    }
}

#[cfg(all(feature = "alloc", target_pointer_width = "64"))]
#[test]
fn scaled_ratios_needing_unavailable_storage() {
    let mut ctx = Context::UNLIMITED;
    let width = ctx.precision();
    // Only exercise refusal on machines that cannot reserve the result.
    if Vec::<u64>::new().try_reserve_exact(width / 19).is_ok() {
        return;
    }
    assert!(
        ctx.div_to_scale(&Decimal::ONE, &Decimal::ONE, (width - 1) as i64)
            .is_nan()
    );
    assert_eq!(ctx.clear_status(), Status::INSUFFICIENT_STORAGE);
    // The first step needs a dense dividend. The second takes the
    // divisibility shortcut but still needs to pad to the context width.
    for gap in [width - 1, width + 1] {
        let step = format!("1e-{gap}").parse::<Decimal>().unwrap();
        assert!(ctx.round_to_increment(&Decimal::ONE, &step).is_nan());
        assert_eq!(ctx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
}
