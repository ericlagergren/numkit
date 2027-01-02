//! Fused product division across scales, mixed encodings and contexts.

#[cfg(all(feature = "apd", feature = "apr"))]
use numkit::Rational;
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, InterchangeContext, Rounding, Scaled96, Scaled128, Scaled256, Status,
};
#[cfg(feature = "apd")]
use numkit::{Context, Decimal};

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn wide_products_and_gaps() -> Test {
    macro_rules! check {
        ($ty:ident) => {{
            let max = $ty::MAX;
            let mode = Rounding::HalfEven;
            assert_eq!(max.checked_mul_div_to(max, max, max.scale(), mode)?, max);
            let x: $ty = "2.10".parse()?;
            let y: $ty = "3.50".parse()?;
            let d: $ty = "2".parse()?;
            assert_eq!(x.checked_mul_div_to(y, d, 2, mode)?.to_string(), "3.68");
            assert_eq!(
                x.checked_mul_div_to(y, $ty::ZERO, 2, mode),
                Err(ConversionError::DivisionByZero)
            );
            assert_eq!(
                max.checked_mul_div_to(max, d, max.scale(), mode),
                Err(ConversionError::Range)
            );
        }};
    }
    check!(Compact64);
    check!(Scaled96);
    check!(Scaled128);
    check!(Scaled256);
    check!(DotNetDecimal);

    const SMALL: Scaled256 = Scaled256::from_i128(1, i32::MAX);
    const HUGE: Scaled256 = Scaled256::from_i128(1, i32::MIN);
    const Z: Result<Scaled256, ConversionError> =
        SMALL.checked_mul_div_to(SMALL, HUGE, i32::MIN, Rounding::Ceiling);
    assert_eq!(Z?, HUGE);
    let z = SMALL.checked_mul_div_to(SMALL, HUGE, i32::MIN, Rounding::HalfUp)?;
    assert_eq!(z.scale(), i32::MIN);
    assert_eq!(z, Scaled256::ZERO);
    let d = DotNetDecimal::ONE;
    assert_eq!(
        d.checked_mul_div_to(d, d, 29, Rounding::Floor),
        Err(ConversionError::Range)
    );
    let z = (-d).checked_mul_div_to(d, DotNetDecimal::TEN, 0, Rounding::Down)?;
    assert!(z.is_sign_negative() && z == DotNetDecimal::ZERO);
    assert_eq!(
        Compact64::ZERO.checked_mul_div_to(Compact64::ZERO, Compact64::MAX, 128, Rounding::Up),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn floating_boundaries() -> Test {
    macro_rules! check {
        ($ty:ident, $other:ident) => {{
            let max = $ty::MAX;
            let d = $other::MAX;
            let tiny = $ty::MIN_POSITIVE_SUBNORMAL;
            let least = $other::MIN_POSITIVE_SUBNORMAL;
            for mode in MODES {
                assert_eq!(max.mul_div_round(d, max, mode), (max, Status::EMPTY));
                assert_eq!(
                    tiny.mul_div_round(least, tiny, mode),
                    (tiny, Status::SUBNORMAL)
                );
                let two: $other = "2".parse()?;
                let (z, flags) = tiny.mul_div_round($ty::ONE, two, mode);
                let (want, expected_flags) = tiny.div_round(two, mode);
                assert_eq!(z.to_bits(), want.to_bits());
                assert_eq!(flags, expected_flags);
                let (z, flags) = max.mul_div_round(d, $ty::ONE, mode);
                let (want, expected_flags) = max.mul_round(d, mode);
                assert_eq!(z.to_bits(), want.to_bits());
                assert_eq!(flags, expected_flags);
            }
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
    Ok(())
}

#[test]
fn exceptional_products() -> Test {
    let mut cx = InterchangeContext::new(Rounding::HalfEven);
    cx.traps = Status::INVALID_OPERATION;
    assert_eq!(
        cx.checked(|c| c.mul_div(Bid64::INFINITY, Dpd64::ZERO, Bid64::NAN)),
        Err(Status::INVALID_OPERATION)
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let signaling: Dpd64 = "-sNaN5".parse()?;
    assert_eq!(
        cx.mul_div(Bid64::NAN, signaling, Bid64::ONE).to_string(),
        "-NaN5"
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.mul_div(Bid64::ZERO, Dpd64::ONE, Bid64::ZERO).is_nan());
    assert_eq!(
        cx.clear_status(),
        Status::INVALID_OPERATION | Status::DIVISION_UNDEFINED
    );
    assert_eq!(
        cx.mul_div(-Bid64::ONE, Dpd64::ONE, Bid64::ZERO),
        Bid64::NEG_INFINITY
    );
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    let zero = cx.mul_div(Bid64::MAX, -Dpd64::MAX, Dpd64::INFINITY);
    assert!(zero.is_zero() && zero.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn fractions_at_target_scales() -> Test {
    for mode in MODES {
        let mut cx = Context::new(12)?.with_rounding(mode);
        for n in [-999, -25, -1, 0, 119, 125, 999] {
            for d in [-7, 2, 11, 20] {
                let x = Scaled128::new(n, 2);
                let y = Scaled128::new(3, -1);
                let divisor = Scaled128::new(d, 1);
                let exact = Rational::new(n * 3 * d.signum(), d.unsigned_abs())?;
                for scale in -2..=3 {
                    let (want, flags) = exact.to_decimal_scale(i64::from(scale), mode)?;
                    let actual = x.checked_mul_div_to(y, divisor, scale, mode)?;
                    let z = cx.mul_div_to_scale(&x, &y, &divisor, i64::from(scale));
                    assert_eq!(z, want);
                    assert_eq!(z.scale(), i64::from(scale));
                    assert_eq!(
                        cx.clear_status().contains(Status::INEXACT),
                        flags.contains(Status::INEXACT)
                    );
                    assert_eq!(actual.scale(), scale);
                    assert_eq!(Decimal::new(actual.coefficient(), scale), want);
                }
            }
        }
    }
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn carry_midpoint_and_limits() -> Test {
    // 1.245 + 1/(3*10^100). Rounding to 34 digits first loses the tail.
    let n: Decimal = format!("3735{}1", "0".repeat(96)).parse()?;
    let d: Decimal = "3E+100".parse()?;
    let mut cx = Context::DECIMAL128;
    let rounded = cx.div(&n, &d);
    assert_eq!(cx.quantize(&rounded, 2), Decimal::new(124, 2));
    cx.clear_status();
    assert_eq!(cx.div_to_scale(&n, &d, 2), Decimal::new(125, 2));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let one = Decimal::ONE;
    let mut cx = Context::new(3)?.with_exponents(-2, 3)?.with_clamp(true);
    let high = Decimal::from(9990);
    assert_eq!(cx.mul_div(&high, &high, &high), high);
    assert_eq!(cx.mul_div_to_scale(&high, &high, &high, -1), high);
    assert_eq!(cx.clear_status(), Status::ROUNDED);
    for scale in [i64::MIN, i64::MAX, -2, 5] {
        assert!(cx.div_to_scale(&one, &one, scale).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(cx.div_to_scale(&Decimal::new(9995, 1), &one, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let tiny: Decimal = "1E-999999999999999999".parse()?;
    cx.rounding = Rounding::Up;
    assert_eq!(
        cx.mul_div_to_scale(&tiny, &tiny, &one, 4),
        Decimal::new(1, 4)
    );
    assert_eq!(
        cx.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL
    );
    assert_eq!(cx.div_to_scale(&one, &Decimal::ZERO, 2), Decimal::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert!(
        cx.mul_div_to_scale(&Decimal::ZERO, &Decimal::INFINITY, &one, 1)
            .is_nan()
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn full_width_final_rounding() -> Test {
    // Use an exact unbounded product, including cases wider than a native
    // coefficient, and let ordinary context division round the quotient.
    for (a, b, d) in [
        (Bid256::MAX, Dpd256::MAX, "7E+1572864".parse::<Bid256>()?),
        (Bid256::MAX, Dpd256::MIN_POSITIVE_SUBNORMAL, "7".parse()?),
        (Bid256::MIN_POSITIVE, "0.123456789".parse()?, "3".parse()?),
        (
            "-1.245".parse()?,
            "1.000000000000000000000000000000000000000000000000000000000000000000001".parse()?,
            "3".parse()?,
        ),
        ("-0.00".parse()?, "1.500".parse()?, "0.1".parse()?),
    ] {
        let product = &a.to_decimal() * &b.to_decimal();
        for mode in MODES {
            let mut cx = Context::DECIMAL256.with_rounding(mode);
            let expected = cx.div(&product, &d.to_decimal());
            let flags = cx.clear_status();
            let (z, status) = a.mul_div_round(b, d, mode);
            assert_eq!(
                z.to_string(),
                expected.to_string(),
                "{a} * {b} / {d} {mode:?}"
            );
            assert_eq!(flags, status);
            let actual = cx.mul_div(&a, &b, &d);
            assert_eq!(actual.to_string(), expected.to_string());
            assert_eq!(cx.clear_status(), status);
        }
    }
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn exact_product_quotient_quantum() -> Test {
    let x: Decimal = "1.234567890123456789012345678901234567".parse()?;
    let y: Decimal = "50.00".parse()?;
    let mut cx = Context::DECIMAL128;
    assert_eq!(cx.mul_div(&x, &y, &x).to_string(), "50.00");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    let mut three = Context::new(3)?;
    assert_eq!(three.mul_div(&x, &y, &x).to_string(), "50.0");
    assert_eq!(three.clear_status(), Status::ROUNDED);

    // Even the unstripped prefix is coarser than the preferred exponent.
    let n: Decimal = "1000000000000000000000000000000000000".parse()?;
    assert_eq!(
        cx.mul_div(&n, &n, &Decimal::from(2)).to_string(),
        "5.000000000000000000000000000000000E+71"
    );
    assert_eq!(cx.clear_status(), Status::ROUNDED);
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn product_quotient_prefix_rounding() -> Test {
    let number = |pattern: &str, len: usize, adjusted: i64| {
        let digits: String = pattern.chars().cycle().take(len).collect();
        format!("{digits}E{}", adjusted - len as i64 + 1).parse::<Decimal>()
    };
    let long = number("1234567890", 1024, 0)?;
    let factor = number("2718281828", 1024, 0)?;
    let divisor = number("8765432109", 1000, 0)?;
    let max = Decimal::from(u128::MAX);
    let near_one: Decimal = format!("1.{}", "0".repeat(200)).parse()?;
    let midpoint: Decimal = format!("1.245{}", "0".repeat(197)).parse()?;
    for (a, b, d) in [
        // Exact heads, a truncated inline head, and a coarser certificate.
        (
            number("3141592653", 34, 3)?,
            number("2718281828", 34, 0)?,
            Decimal::from(7),
        ),
        (
            max.clone(),
            number("2718281828", 37, -1)?,
            number("9999", 38, 0)?,
        ),
        (max.clone(), number("2718281828", 37, -1)?, max),
        (long.clone(), number("9876543210", 1024, 0)?, long.clone()),
        // Near the normal, smallest subnormal, and overflow boundaries.
        (
            number("3141592653", 1000, -2)?,
            factor.clone(),
            divisor.clone(),
        ),
        (
            number("3141592653", 1000, -35)?,
            factor.clone(),
            divisor.clone(),
        ),
        (number("3141592653", 1000, 7)?, factor, divisor),
        // The same leading digits can hide a tie or a later nonzero digit.
        (
            format!("1.244{}", "9".repeat(197)).parse()?,
            near_one.clone(),
            near_one.clone(),
        ),
        (midpoint.clone(), near_one.clone(), near_one.clone()),
        (
            format!("1.245{}1", "0".repeat(196)).parse()?,
            near_one.clone(),
            near_one.clone(),
        ),
        // A denominator tail on either side of one can resolve the tie.
        (
            midpoint.clone(),
            near_one.clone(),
            format!("1.{}1", "0".repeat(199)).parse()?,
        ),
        (
            midpoint,
            near_one,
            format!("0.{}", "9".repeat(200)).parse()?,
        ),
    ] {
        for a in [a.clone(), -a] {
            let product = &a * &b;
            for p in [1, 3, 16, 34, 35] {
                for mode in MODES {
                    let mut cx = Context::new(p)?
                        .with_exponents(-2, 3)?
                        .with_clamp(true)
                        .with_rounding(mode);
                    let want = cx.div(&product, &d);
                    let flags = cx.clear_status();
                    let got = cx.mul_div(&a, &b, &d);
                    assert!(
                        got.total_cmp(&want).is_eq(),
                        "p={p} {mode:?}: {got} != {want}"
                    );
                    assert_eq!(cx.clear_status(), flags, "p={p} {mode:?}, quotient {want}");
                }
            }
        }
    }
    Ok(())
}
