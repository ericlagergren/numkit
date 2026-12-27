//! Single rounding to a multiple of a runtime step.

use numkit::{
    Compact64, ConversionError, DotNetDecimal, Numeric, Rounding, Scaled96, Scaled128, Scaled256,
};

#[test]
fn runtime_widths() {
    macro_rules! check {
        ($ty:ident) => {{
            let step = "0.05".parse::<$ty>().unwrap();
            for (amount, expected) in [
                ("1.025", "1.00"),
                ("1.075", "1.10"),
                ("-1.025", "-1.00"),
                ("-1.075", "-1.10"),
                ("3", "3.00"),
                ("3.000", "3.00"),
            ] {
                let x = amount.parse::<$ty>().unwrap();
                let z = x
                    .checked_round_to_increment(step, Rounding::HalfEven)
                    .unwrap();
                assert_eq!(z.to_string(), expected);
            }
            for bad in [$ty::ZERO, "-1".parse::<$ty>().unwrap()] {
                assert_eq!(
                    $ty::ZERO.checked_round_to_increment(bad, Rounding::Up),
                    Err(ConversionError::Invalid)
                );
            }
        }};
    }
    check!(Compact64);
    check!(Scaled96);
    check!(Scaled128);
    check!(Scaled256);
    check!(DotNetDecimal);
}

#[test]
fn integer_oracle() {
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
        for (unit, scale) in [(5, 2), (25, 2), (25, 1), (3, 4), (7, -1)] {
            let step = Scaled128::new(unit, scale);
            for x in -120i128..=120 {
                let a = Scaled128::new(125 * x, 3);
                // Compare in ten-thousandths, then store at the step scale.
                let n = a.coefficient().abs() * 10;
                let d = unit * 10i128.pow((4 - scale) as u32);
                let (q, r) = (n / d, n % d);
                let away = r != 0
                    && match mode {
                        Rounding::HalfEven => 2 * r > d || (2 * r == d && q % 2 == 1),
                        Rounding::HalfUp => 2 * r >= d,
                        Rounding::HalfDown => 2 * r > d,
                        Rounding::HalfCeiling => 2 * r > d || (2 * r == d && x > 0),
                        Rounding::HalfFloor => 2 * r > d || (2 * r == d && x < 0),
                        Rounding::Down => false,
                        Rounding::Up => true,
                        Rounding::Floor => x < 0,
                        Rounding::Ceiling => x > 0,
                        Rounding::ZeroFiveUp => q % 5 == 0,
                    };
                let expected = x.signum() * (q + i128::from(away)) * unit;
                let z = a.checked_round_to_increment(step, mode).unwrap();
                assert_eq!((z.coefficient(), z.scale()), (expected, scale));
            }
        }
    }
}

#[test]
fn dotnet_zero_sign_and_overflow() {
    let step = DotNetDecimal::new(false, 25, 2).unwrap();
    for m in [0, 1] {
        let x = DotNetDecimal::new(true, m, 3).unwrap();
        let z = x
            .checked_round_to_increment(step, Rounding::HalfEven)
            .unwrap();
        assert_eq!(z, DotNetDecimal::ZERO);
        assert!(z.is_sign_negative());
        assert_eq!(z.scale(), 2);
    }
    assert_eq!(
        DotNetDecimal::MAX.checked_round_to_increment(DotNetDecimal::TWO, Rounding::Up),
        Err(ConversionError::Range)
    );
}

#[test]
fn wide_counts_and_extreme_gaps() {
    const HUGE: Scaled256 = Scaled256::from_i128(1, i32::MIN);
    const TINY: Scaled256 = Scaled256::from_i128(1, i32::MAX);
    const ROUNDED: Result<Scaled256, ConversionError> =
        HUGE.checked_round_to_increment(TINY, Rounding::HalfEven);
    let exact = ROUNDED.unwrap();
    assert_eq!(exact, HUGE);
    assert_eq!(exact.scale(), i32::MIN + 76);
    let third = Scaled256::from_i128(3, i32::MAX);
    assert_eq!(
        HUGE.checked_round_to_increment(third, Rounding::Down),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        TINY.checked_round_to_increment(HUGE, Rounding::Up),
        Ok(HUGE)
    );
    let zero = TINY
        .checked_round_to_increment(HUGE, Rounding::HalfEven)
        .unwrap();
    assert_eq!(zero, Scaled256::ZERO);
    assert_eq!(zero.scale(), i32::MIN);

    // The expanded count fits eight limbs but not four. Only the exact
    // multiple is allowed, even if another rounded value would fit.
    let one = Scaled256::from_i128(1, 0);
    for scale in [78, 153, 154] {
        let unit = Scaled256::from_i128(1, scale);
        let exact = one.checked_round_to_increment(unit, Rounding::Up).unwrap();
        assert_eq!(exact, one);
        assert_eq!(exact.scale(), 76);
        let three = Scaled256::from_i128(3, scale);
        assert_eq!(
            one.checked_round_to_increment(three, Rounding::Up),
            Err(ConversionError::Inexact)
        );
    }
    let two = Scaled256::from_i128(2, i32::MIN);
    assert_eq!(
        Scaled256::MAX.checked_round_to_increment(two, Rounding::Up),
        Err(ConversionError::Range)
    );
}

#[test]
fn exact_narrowing_and_step_digits() {
    // Rounding up crosses the 56-bit boundary but a trailing zero can
    // be removed. The same carry on a fixed scale would overflow.
    let a = Compact64::new((1 << 55) - 1, 0).unwrap();
    let ten = Compact64::new(10, 0).unwrap();
    let z = a.checked_round_to_increment(ten, Rounding::Up).unwrap();
    assert_eq!((z.coefficient(), z.scale()), ((1 << 55) / 10 + 1, -1));

    // The truncated multiple ends in 0, but its step count is 6.
    let x = Numeric::<3, 0>::from_i128(31).unwrap();
    let step = Numeric::from_i128(5).unwrap();
    assert_eq!(
        x.checked_round_to_increment(step, Rounding::ZeroFiveUp),
        Numeric::from_i128(30)
    );
    let unit = Scaled256::from_i128(1, i32::MAX);
    assert_eq!(
        Scaled256::MIN.checked_round_to_increment(unit, Rounding::HalfEven),
        Ok(Scaled256::MIN)
    );
}
