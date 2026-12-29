//! Independent fixed destination precision, width, scale and final flags.
use numkit::{
    Bid128, Bid256, BorrowedDot, BorrowedSum, ConversionError, Dpd64, Dpd128, Dpd256, ExactDot,
    ExactSum, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const EVEN: Rounding = Rounding::HalfEven;

#[test]
fn fixed_inputs_have_independent_width_precision_and_scale() -> Test {
    macro_rules! source {
        ($s:ty) => {{
            let mut sum = ExactSum::<$s>::new();
            let mut dot = ExactDot::<$s>::new();
            let x: $s = "1.245".parse()?;
            sum.push(x)?;
            dot.add_product(x, "2.000".parse()?)?;
            assert_eq!(
                sum.try_finish_fixed::<Numeric<3, 2>>(EVEN)?,
                (Numeric::from_i128(124)?, Status::ROUNDED | Status::INEXACT)
            );
            assert_eq!(
                dot.try_finish_fixed::<Fixed32<2>>(EVEN)?,
                (Fixed32::from_raw(249), Status::ROUNDED)
            );
            assert_eq!(
                dot.try_finish_fixed::<Numeric<8, 7>>(EVEN)?,
                (Numeric::from_i128(24_900_000)?, Status::EMPTY)
            );
            assert_eq!(
                sum.try_finish_fixed::<Fixed256<4>>(EVEN)?,
                (Fixed256::from_i128(12_450), Status::EMPTY)
            );
        }};
    }
    source!(Fixed32<3>);
    source!(Fixed64<3>);
    source!(Fixed96<3>);
    source!(Fixed128<3>);
    source!(Fixed256<3>);
    source!(Numeric<4, 3>);
    let mut sum = ExactSum::<Fixed32<0>>::new();
    sum.push(Fixed32::MAX)?;
    sum.push(Fixed32::MAX)?;
    assert_eq!(sum.finish(), Err(ConversionError::Range));
    assert_eq!(
        sum.try_finish_fixed::<Fixed64<0>>(EVEN)?.0.raw(),
        4_294_967_294
    );
    Ok(())
}

#[test]
fn checked_after_rounding_including_negative_scale() -> Test {
    let inexact = Status::INEXACT | Status::ROUNDED;
    for sign in [-1, 1] {
        let mut sum = ExactSum::<Fixed64<2>>::new();
        sum.push(Fixed64::from_raw(sign * 995_000))?;
        // Numeric<2, -2> permits at most 9900 in magnitude.
        assert_eq!(
            sum.try_finish_fixed::<Numeric<2, -2>>(EVEN),
            Err(ConversionError::Range)
        );
        assert_eq!(
            sum.try_finish_fixed::<Numeric<2, -2>>(Rounding::HalfDown)?,
            (Numeric::from_i128(i128::from(sign) * 99)?, inexact)
        );
        assert_eq!(
            sum.try_finish_fixed::<Numeric<3, -2>>(EVEN)?,
            (Numeric::from_i128(i128::from(sign) * 100)?, inexact)
        );
    }
    // Widening the destination precision can rescue a product that
    // cannot be represented in the source's precision at this scale.
    let mut dot = ExactDot::<Numeric<2, 0>>::new();
    dot.add_product(Numeric::from_i128(99)?, Numeric::from_i128(99)?)?;
    assert_eq!(dot.finish_round::<0>(EVEN), Err(ConversionError::Range));
    assert_eq!(
        dot.try_finish_fixed::<Numeric<4, 0>>(EVEN)?,
        (Numeric::from_i128(9801)?, Status::EMPTY)
    );
    Ok(())
}

#[test]
fn extreme_scales_and_borrowed_decimal256() -> Test {
    let mut sum = ExactSum::<Fixed32<{ i16::MIN }>>::new();
    sum.push(Fixed32::from_raw(1))?;
    assert_eq!(
        sum.try_finish_fixed::<Fixed256<{ i16::MAX }>>(EVEN),
        Err(ConversionError::Range)
    );
    let mut dot = ExactDot::<Fixed64<{ i16::MAX }>>::new();
    dot.add_product(Fixed64::from_raw(-1), Fixed64::from_raw(1))?;
    assert_eq!(
        dot.try_finish_fixed::<Fixed32<{ i16::MIN }>>(Rounding::Floor)?,
        (Fixed32::from_raw(-1), Status::INEXACT | Status::ROUNDED)
    );
    let mut words = vec![0; BorrowedDot::<Dpd256>::WORDS];
    {
        let mut sum = BorrowedSum::<Bid256>::new(&mut words)?;
        sum.push(Bid256::MAX)?;
        assert_eq!(
            sum.try_finish_fixed::<Fixed96<2>>(EVEN),
            Err(ConversionError::Range)
        );
        sum.push(-Bid256::MAX)?;
        sum.push("1.245".parse()?)?;
        sum.push(Bid256::MIN_POSITIVE_SUBNORMAL)?;
        assert_eq!(
            sum.try_finish_fixed::<Fixed96<2>>(EVEN)?,
            (Fixed96::from_raw(125)?, Status::INEXACT | Status::ROUNDED)
        );
    }
    let mut dot = BorrowedDot::<Dpd256>::new(&mut words)?;
    let tiny = Dpd256::MIN_POSITIVE_SUBNORMAL;
    dot.add_product(Dpd256::MAX, Dpd256::MAX)?;
    dot.add_product(-Dpd256::MAX, Dpd256::MAX)?;
    dot.add_product(-tiny, tiny)?;
    assert_eq!(
        dot.try_finish_fixed::<Numeric<1, -1>>(Rounding::Floor)?,
        (Numeric::from_i128(-1)?, Status::INEXACT | Status::ROUNDED)
    );
    Ok(())
}

#[test]
fn preferred_quantum_zero_and_exact_cancellation() -> Test {
    let mut sum = ExactSum::<Dpd64>::new();
    for x in ["-0.0000", "1.2300", "-1.23"] {
        sum.push(x.parse()?)?;
        let got = sum.try_finish_fixed::<Fixed128<2>>(Rounding::Floor)?;
        let want = if x == "1.2300" {
            (Fixed128::from_raw(123), Status::ROUNDED)
        } else {
            (Fixed128::ZERO, Status::EMPTY)
        };
        assert_eq!(got, want);
    }
    let mut dot = ExactDot::<Dpd128>::new();
    dot.add_product("1".parse()?, "2".parse()?)?;
    dot.add_product("-0e-200".parse()?, "0.01".parse()?)?;
    assert_eq!(
        dot.try_finish_fixed::<Fixed32<0>>(EVEN)?,
        (Fixed32::from_raw(2), Status::ROUNDED)
    );
    Ok(())
}

#[test]
fn carry_at_both_77_digit_limits_with_a_remote_sticky_bit() -> Test {
    type Wide = Fixed256<0>;
    let flags = Status::INEXACT | Status::ROUNDED;
    for (edge, sign) in [(Wide::MAX, ""), (Wide::MIN, "-")] {
        let mut sum = ExactSum::<Bid128>::new();
        let text = edge.to_string();
        let digits = text.trim_start_matches('-');
        assert_eq!(digits.len(), 77);
        // Supply the exact endpoint in small pieces, then add 1/2 in
        // the direction away from zero. MAX is odd and MIN is even.
        let mut exponent = digits.len();
        for part in digits.as_bytes().chunks(30) {
            exponent -= part.len();
            sum.push(format!("{sign}{}e{exponent}", std::str::from_utf8(part)?).parse()?)?;
        }
        sum.push(format!("{sign}0.5").parse()?)?;
        let tie = if edge == Wide::MAX {
            Err(ConversionError::Range)
        } else {
            Ok((edge, flags))
        };
        assert_eq!(sum.try_finish_fixed::<Wide>(EVEN), tie);
        let tiny: Bid128 = format!("{sign}1e-1000").parse()?;
        sum.push(-tiny)?;
        assert_eq!(sum.try_finish_fixed::<Wide>(EVEN)?, (edge, flags));
        sum.push(tiny)?;
        sum.push(tiny)?;
        assert_eq!(
            sum.try_finish_fixed::<Wide>(EVEN),
            Err(ConversionError::Range)
        );
        assert_eq!(sum.try_finish_fixed::<Wide>(Rounding::Down)?, (edge, flags));
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn exact_decimal_totals_quantized_at_the_destination_scale() -> Test {
    use numkit::{Context, Decimal};

    for (x, y, z) in [
        ("1.245", "-2.5", "1e-3000"),
        ("1.245", "1.0000", "-1e-3000"),
        ("-1.245", "-1.0000", "-1e-3000"),
        ("1e-3000", "1e-2000", "0"),
        ("1250", "1.2000", "0.00000"),
        ("-9950", "2.5", "0"),
        ("21474836.475", "0.1", "0.000"),
        ("1e74", "2", "0.005"),
        ("-5.79e74", "1.0001", "1e-200"),
        ("9.99", "0.5", "-9.99"),
    ] {
        let (x, y, z) = (
            x.parse::<Bid128>()?,
            y.parse::<Bid128>()?,
            z.parse::<Bid128>()?,
        );
        let mut sum = ExactSum::<Bid128>::new();
        sum.push(x)?;
        sum.push(z)?;
        let mut dot = ExactDot::<Bid128>::new();
        dot.add_product(x, y)?;
        let mut tail = ExactDot::<Bid128>::new();
        tail.add_product(z, Bid128::ONE)?;
        dot.merge(&tail)?;
        let (a, b, c) = (Decimal::from(x), Decimal::from(y), Decimal::from(z));
        let total = &a + &c;
        let product = &(&a * &b) + &c;
        for mode in [
            EVEN,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Up,
            Rounding::Down,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::ZeroFiveUp,
        ] {
            macro_rules! check {
                ($d:ty) => {
                    for (got, exact) in [
                        (sum.try_finish_fixed::<$d>(mode), &total),
                        (dot.try_finish_fixed::<$d>(mode), &product),
                    ] {
                        let mut cx = Context::new(128)?.with_rounding(mode);
                        let value = cx.quantize(exact, i64::from(<$d>::SCALE));
                        assert!(value.is_finite());
                        let expected = <$d>::round_from(&value, mode).map(|n| (n, cx.status()));
                        assert_eq!(got, expected, "{x} {y} {z} {mode:?} {value:e}");
                    }
                };
            }
            check!(Fixed32<2>);
            check!(Fixed64<0>);
            check!(Fixed96<3>);
            check!(Fixed128<-1>);
            check!(Fixed256<2>);
            check!(Numeric<2, -2>);
            check!(Numeric<3, 2>);
            check!(Numeric<76, 2>);
        }
    }
    Ok(())
}
