//! No size limits: long operands, wide contexts and huge arguments.
//!
//! References for transcendental values come from Arb (python-flint 0.9.0)
//! with at least 100 guard digits.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    Ball, Complex, Context, ConversionError::Range, Decimal, Interval, MAX_PRECISION, Rational,
    Round, Rounding, Status, Term,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn inexact() -> Status {
    Status::INEXACT | Status::ROUNDED
}

fn exact_power(x: &Decimal, n: i32) -> Decimal {
    let mut cx = Context::UNLIMITED;
    cx.powi(x, n)
}

/// Compare the first 20 and last 30 significant digits.
#[track_caller]
fn digits(x: &Decimal, p: usize, first: &str, last: &str) {
    let text = x.coefficient().to_string();
    assert_eq!(text.len(), p);
    assert!(text.starts_with(first), "{}", &text[..20]);
    assert!(text.ends_with(last), "{}", &text[p - 30..]);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn coefficient_and_series_above_ten_million_digits() -> Test {
    let mut wide = Context::new(MAX_PRECISION + 1)?;
    let tail = "1e-10000000".parse::<Decimal>()?;
    let expected = wide.add(&Decimal::ONE, &tail);
    assert_eq!(expected.precision(), MAX_PRECISION + 1);
    assert_eq!(&expected + Decimal::ZERO, expected);
    assert_eq!(expected.checked_div_exact(&Decimal::ONE)?, expected);
    let got = wide.wallis([
        Term {
            a: Decimal::ZERO,
            b: Decimal::ONE,
        },
        Term {
            a: tail,
            b: Decimal::ONE,
        },
    ]);
    assert_eq!(got.as_ref(), Some(&expected));
    assert_eq!(wide.status(), Status::EMPTY);
    let padded = Decimal::ONE.try_quantize(10_000_000, Rounding::HalfEven)?;
    assert_eq!(padded.precision(), MAX_PRECISION + 1);
    assert_eq!(padded, Decimal::ONE);
    Ok(())
}

#[test]
fn subnormal_round_trip() -> Test {
    for precision in [MAX_PRECISION + 2, Context::MAX_PRECISION] {
        let mut cx = Context::new(precision)?;
        let x = cx.parse(&format!("1e{}", cx.etiny()));
        assert_eq!(cx.status(), Status::SUBNORMAL);
        assert_eq!(x.exponent(), cx.etiny());
        assert_eq!(x.to_string().parse::<Decimal>()?, x);
        assert_eq!(
            Decimal::from_parts(false, x.coefficient(), x.exponent())?,
            x
        );
        #[cfg(feature = "serde")]
        assert_eq!(
            postcard::from_bytes::<Decimal>(&postcard::to_allocvec(&x)?)?,
            x
        );
    }
    Ok(())
}

#[test]
fn exact_contexts_have_no_expansion_limit() -> Test {
    let mut cx = Context::UNLIMITED;
    assert_eq!(cx.precision(), Context::MAX_PRECISION);
    let high = "1e10000001".parse::<Decimal>()?;
    let sum = cx.add(&high, &Decimal::ONE);
    assert_eq!(sum.precision(), 10_000_002);
    assert_eq!(cx.sub(&sum, &high), Decimal::ONE);
    let mean = cx.mean(&[high.clone(), Decimal::from(2)])?;
    assert_eq!(mean.precision(), 10_000_001);
    assert_eq!(
        cx.mean(&[high.clone(), -&high, Decimal::from(3)])?,
        Decimal::ONE
    );
    assert_eq!(&high % Decimal::from(3), Decimal::ONE);
    assert_eq!(cx.status(), Status::EMPTY);
    // A context rounds the same sum without expanding the exponent.
    let huge = "1e999999999999999999".parse::<Decimal>()?;
    let mut finite = Context::DEFAULT;
    assert_eq!(finite.add(&huge, &Decimal::ONE), huge);
    assert_eq!(finite.clear_status(), inexact());
    assert!(finite.rem(&high, &Decimal::from(3)).is_nan());
    assert!(finite.status().contains(Status::DIVISION_IMPOSSIBLE));
    // The allocator cannot hold the exact sum.
    assert!(cx.add(&huge, &Decimal::ONE).is_nan());
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    // Nor the digits of 3^(10^16), which this precision would keep. On
    // 32-bit targets the maximum is smaller and its digits do fit, so the
    // same call would start a computation with 268 million digits.
    #[cfg(target_pointer_width = "64")]
    {
        let mut wide = Context::new(Context::MAX_PRECISION)?;
        let n = Decimal::new(10_i128.pow(16), 0);
        for f in [Context::pow, Context::pow_certified] {
            assert!(f(&mut wide, &Decimal::from(3), &n).is_nan());
            assert_eq!(wide.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn exact_conversions_have_no_digit_limit() -> Test {
    let x = "1e10000001".parse::<Decimal>()?;
    assert_eq!(x.to_bigint()?.bits(), 33_219_285);
    let y = "1e-10000001".parse::<Decimal>()?;
    assert_eq!(y.to_ratio()?.1.bits(), 33_219_285);
    assert_eq!(y.to_rational()?.denominator().bits(), 33_219_285);
    let (padded, _) = Rational::ONE.to_decimal_scale(10_000_001, Rounding::Up)?;
    assert_eq!(padded.precision(), 10_000_002);
    assert_eq!(
        Rational::ZERO
            .to_decimal_scale(10_000_001, Rounding::Up)?
            .0
            .scale(),
        10_000_001
    );
    let power = Rational::from_integer(2).checked_powi(40_000_000)?;
    assert_eq!(power.numerator().bits(), 40_000_001);
    // The allocator cannot hold these.
    let huge = "1e999999999999999999".parse::<Decimal>()?;
    assert_eq!(huge.to_bigint(), Err(Range));
    assert_eq!(huge.to_ratio(), Err(Range));
    assert_eq!(huge.to_rational(), Err(Range));
    assert_eq!(
        Rational::new(1, 3)?.to_repeating_decimal(usize::MAX)?,
        "0.(3)"
    );
    let mut buf = [b'x'; 5];
    let v = "-9.99".parse::<Decimal>()?;
    assert_eq!(
        v.write_fixed(1, Rounding::HalfEven, &mut buf[..4]),
        Err(Range)
    );
    assert_eq!(buf, [b'x'; 5]);
    assert_eq!(v.write_fixed(1, Rounding::HalfEven, &mut buf)?, "-10.0");
    Ok(())
}

#[test]
fn root_and_half_turn_shortcuts() -> Test {
    let mut cx = Context::new(MAX_PRECISION + 1)?;
    assert_eq!(cx.cbrt(&Decimal::from(8)), Decimal::from(2));
    assert_eq!(
        cx.hypot3(&Decimal::from(12), &Decimal::from(4), &Decimal::from(3)),
        Decimal::from(13)
    );
    assert_eq!(cx.status(), Status::EMPTY);
    let mut cx = Context::DEFAULT;
    for (s, want) in [("0.5", 1), ("1.5", -1), ("-1.5", 1)] {
        for zeros in [99_900, 200_000] {
            let half = format!("{s}{}", "0".repeat(zeros)).parse::<Decimal>()?;
            assert_eq!(cx.sin_pi(&half), Decimal::from(want));
            assert!(cx.cos_pi(&half).is_zero());
        }
    }
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn constants_past_one_hundred_thousand_digits() -> Test {
    let p = 120_000;
    let mut cx = Context::new(p)?;
    digits(
        &cx.pi(),
        p,
        "31415926535897932384",
        "302426196275898594151378051581",
    );
    digits(
        &cx.e(),
        p,
        "27182818284590452353",
        "737608691678887530276339571474",
    );
    digits(
        &cx.ln(&Decimal::from(2)),
        p,
        "69314718055994530941",
        "473834147534550290294413578186",
    );
    digits(
        &cx.sqrt(&Decimal::from(2)),
        p,
        "14142135623730950488",
        "166233538913780827866877196068",
    );
    digits(
        &cx.cbrt(&Decimal::from(2)),
        p,
        "12599210498948731647",
        "848835681263382829066336705224",
    );
    assert_eq!(cx.status(), inexact());
    Ok(())
}

/// The gap to one, 10^-100001, is below the old limit on working digits.
#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn logarithms_next_to_one() -> Test {
    let zeros = "0".repeat(100_000);
    let above: Decimal = format!("1.{zeros}1").parse()?;
    let below: Decimal = format!("0.{}", "9".repeat(100_001)).parse()?;
    let mut cx = Context::DEFAULT;
    for (got, want) in [
        (cx.ln_certified(&above), "1.000000000000000E-100001"),
        (cx.ln(&above), "1.000000000000000E-100001"),
        (
            cx.log_base_certified(&above, &Decimal::from(2)),
            "1.442695040888963E-100001",
        ),
        (
            cx.log_base(&above, &Decimal::from(2)),
            "1.442695040888963E-100001",
        ),
        (cx.acosh_certified(&above), "4.472135954999579E-50001"),
        (cx.acosh(&above), "4.472135954999579E-50001"),
        (cx.atanh_certified(&below), "115130.7525158391"),
        (cx.atanh(&below), "115130.7525158391"),
        (cx.acos_certified(&below), "4.472135954999579E-50001"),
        (cx.acos(&below), "4.472135954999579E-50001"),
    ] {
        assert_eq!(got.to_string(), want);
    }
    assert_eq!(cx.clear_status(), inexact());
    // (1 + ε)^(1/ε) differs from e by a factor of about 1 − ε/2.
    let y = Decimal::new(1, -100_001);
    assert_eq!(cx.pow(&above, &y).to_string(), "2.718281828459045");
    assert_eq!(
        cx.pow_certified(&above, &y).to_string(),
        "2.718281828459045"
    );
    let mut floor = cx.with_rounding(Rounding::Floor);
    assert_eq!(
        floor.ln_certified(&above).to_string(),
        "9.999999999999999E-100002"
    );
    Ok(())
}

/// The last digit of a long operand can decide a direction.
#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn long_operands_next_to_a_midpoint() -> Test {
    let zeros = "0".repeat(150_000);
    // Midpoints at p = 4, displaced by 10^-150004 relative to one. The
    // correction to the identity is below 10^-150010.
    let x: Decimal = format!("1.2345{zeros}1e-80000").parse()?;
    let tie: Decimal = "1.2345e-80000".parse()?;
    let mut cx = Context::new(4)?;
    for f in [
        Context::sin,
        Context::sin_certified,
        Context::tan,
        Context::tan_certified,
        Context::atan,
        Context::atan_certified,
        Context::asinh,
        Context::asinh_certified,
        Context::sinh,
        Context::sinh_certified,
        Context::tanh,
        Context::tanh_certified,
        Context::exp_m1,
        Context::exp_m1_certified,
    ] {
        assert_eq!(f(&mut cx, &x).to_string(), "1.235E-80000");
        assert_eq!(cx.clear_status(), inexact());
        let _ = f(&mut cx, &tie);
        assert_eq!(cx.clear_status(), inexact());
    }
    // The first correction to a tie decides: ± x³ for odd functions.
    assert_eq!(cx.sin(&tie).to_string(), "1.234E-80000");
    assert_eq!(cx.tan(&tie).to_string(), "1.235E-80000");
    assert_eq!(cx.exp_m1(&tie).to_string(), "1.235E-80000");
    assert_eq!(cx.exp_m1(&-&tie).to_string(), "-1.234E-80000");
    Ok(())
}

#[test]
fn rational_logarithms_of_long_powers() -> Test {
    let mut cx = Context::DEFAULT;
    let x = exact_power(&Decimal::from(3), 300_001);
    assert!(x.precision() > 100_000);
    for f in [Context::log_base, Context::log_base_certified] {
        assert_eq!(f(&mut cx, &x, &Decimal::from(9)).to_string(), "150000.5");
        assert_eq!(cx.clear_status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn fractional_powers_with_exact_results() -> Test {
    // 2^2048 to the power 2^-11 is exactly two.
    let x = exact_power(&Decimal::from(2), 2048);
    let y = Decimal::ONE / Decimal::from(2048);
    let mut cx = Context::DEFAULT;
    for f in [Context::pow, Context::pow_certified] {
        assert_eq!(f(&mut cx, &x, &y), Decimal::from(2));
        cx.clear_status();
        assert_eq!(
            f(&mut cx, &Decimal::from(2), &y).to_string(),
            "1.000338508052682"
        );
        assert_eq!(cx.clear_status(), inexact());
    }
    // The square root of (1 + 10^-200000)² is exact and very long.
    let long: Decimal = format!("1.{}1", "0".repeat(199_999)).parse()?;
    let square = &long * &long;
    for mode in [Rounding::Floor, Rounding::HalfEven, Rounding::Ceiling] {
        let mut cx = Context::new(200_001)?.with_rounding(mode);
        assert_eq!(cx.pow(&square, &Decimal::new(5, 1)), long);
        assert_eq!(cx.sqrt(&square), long);
    }
    Ok(())
}

#[test]
fn distinguish_perfect_powers_from_their_neighbors() {
    for degree in [5, 32, 33, 125] {
        let base = Decimal::from(17);
        let power = exact_power(&base, degree);
        let mut cx = Context::UNLIMITED;
        assert_eq!(cx.nth_root(&power, degree as u32), base);
        assert_eq!(cx.clear_status(), Status::EMPTY);
        // ±10 preserves both valuations, so rejection has to come
        // from the integer root test.
        for delta in [-10, 10] {
            let near = &power + &Decimal::from(delta);
            assert!(cx.nth_root(&near, degree as u32).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
    }
}

#[test]
fn roots_of_large_degree() -> Test {
    let mut cx = Context::DEFAULT;
    let three = Decimal::from(3);
    assert_eq!(cx.nth_root(&three, 1500).to_string(), "1.000732676468818");
    assert_eq!(
        cx.nth_root(&three, 100_003).to_string(),
        "1.000010985853657"
    );
    assert_eq!(cx.clear_status(), inexact());
    // An exact root of a long radicand, and a midpoint at p = 3.
    let x = Decimal::new(1235, 3);
    let power = exact_power(&x, 60_000);
    assert_eq!(cx.nth_root(&power, 60_000), x);
    let mut narrow = Context::new(3)?;
    assert_eq!(narrow.nth_root(&power, 60_000).to_string(), "1.24");
    assert_eq!(cx.nth_root(&Decimal::ONE, u32::MAX), Decimal::ONE);
    Ok(())
}

#[test]
fn complex_functions_agree_across_exponent_gaps() -> Test {
    let far = Complex::<Decimal>::new("1e5000000".parse()?, "1e-5000001".parse()?);
    let mut cx = Context::new(16)?;
    assert_eq!(far.abs_with(&mut cx)?, "1e5000000".parse()?);
    assert_eq!(cx.status(), inexact());
    Ok(())
}

#[test]
fn fused_products_into_a_destination() -> Test {
    let x = "123456789012345678901234567890123456789e5000001".parse::<Decimal>()?;
    let z = Decimal::from(-7);
    let mut out = Decimal::ZERO;
    let mut cx = Context::UNLIMITED;
    let want = cx.fma(&x, &x, &z);
    assert_eq!(want.precision(), 10_000_002 + 77);
    assert_eq!(cx.fma_into(&mut out, &x, &x, &z), &want);
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn interval_powers_of_ten() -> Test {
    let half = Interval::new(Decimal::new(5, 1), Decimal::new(5, 1))?;
    let mut cx = Context::new(60)?;
    let image = half.exp10_with(&mut cx)?;
    let mut down = cx.with_rounding(Rounding::Floor);
    let mut up = cx.with_rounding(Rounding::Ceiling);
    let ten = Decimal::from(10);
    assert_eq!(image.as_bounds().0, &down.sqrt_round(&ten, Rounding::Floor));
    assert_eq!(image.as_bounds().1, &up.sqrt_round(&ten, Rounding::Ceiling));
    Ok(())
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn wide_complex_powers_and_balls_keep_every_digit() -> Test {
    let mut cx = Context::new(MAX_PRECISION + 100)?;
    let third = Complex::new(Decimal::from(3), Decimal::ZERO).powi_with(-3, &mut cx)?;
    assert_eq!(third.re, cx.div(&Decimal::ONE, &Decimal::from(27)));
    let seven = Ball::new(Decimal::from(7), Decimal::ZERO)?;
    let x = Ball::new(Decimal::ONE, Decimal::ZERO)?.div_direct(&seven, &mut cx)?;
    assert!(x.radius().adjusted() < -(MAX_PRECISION as i64) - 99);
    let mut cx = Context::new(100_010)?;
    let z = Complex::new(Decimal::from(2), Decimal::ONE);
    assert_eq!(z.ln_with(&mut cx)?.re.precision(), 100_010);
    Ok(())
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn trigonometry_of_a_huge_argument() -> Test {
    let x = "1e1572865".parse::<Decimal>()?;
    let mut cx = Context::DEFAULT;
    assert_eq!(cx.sin(&x).to_string(), "-0.2717699159793324");
    assert_eq!(cx.cos_certified(&x).to_string(), "-0.9623622565170491");
    assert_eq!(cx.tan_certified(&x).to_string(), "0.2823987683836578");
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        cx.powi(&Decimal::from(2), 10_000_001).precision(),
        3_010_301
    );
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn near_one_power_needs_the_full_logarithm_guard() -> Test {
    let x: Decimal = format!("1.{}1", "0".repeat(99)).parse()?;
    let mut cx = Context::new(16)?;
    let y = Decimal::new(1, -100);
    assert_eq!(cx.pow(&x, &y).to_string(), "2.718281828459045");
    assert_eq!(cx.status(), inexact());
    Ok(())
}

#[test]
fn padded_square_does_not_claim_inexactness() -> Test {
    for zeros in [100, 200_000] {
        let x: Decimal = format!("2.{}", "0".repeat(zeros)).parse()?;
        let mut cx = Context::new(16)?;
        assert_eq!(cx.powi(&x, 2), Decimal::from(4));
        assert_eq!(cx.status(), Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn gamma_half_beyond_the_series_limit() -> Test {
    // MPFR gamma(0.5) at 15,000 bits in both directions agrees through
    // digit 4098. The first discarded digit is 2.
    for (mode, last) in [
        (Rounding::Floor, "345333090296109499874937413478"),
        (Rounding::Ceiling, "345333090296109499874937413479"),
    ] {
        let mut cx = Context::new(4097)?.with_rounding(mode);
        let y = cx.gamma(&Decimal::new(5, 1));
        assert_eq!(cx.status(), inexact());
        digits(&y, 4097, "17724538509055160272", last);
    }
    Ok(())
}

#[cfg(target_pointer_width = "32")]
#[test]
fn expansion_requires_an_addressable_digit_count() -> Test {
    let huge = "1e4294967296".parse::<Decimal>()?;
    assert_eq!(huge.to_bigint(), Err(Range));
    let mut cx = Context::UNLIMITED;
    assert!(cx.quantize(&huge, 0).is_nan());
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[cfg(target_pointer_width = "32")]
#[test]
fn integer_power_requires_an_addressable_exponent() -> Test {
    let n = "4294967296".parse::<Decimal>()?;
    for f in [Context::pow, Context::pow_certified] {
        let mut cx = Context::UNLIMITED;
        // 2 requires a large power, 10 requires all the preferred zeros.
        for base in [2, 10] {
            let z = f(&mut cx, &Decimal::from(base), &n);
            assert!(z.is_nan(), "got {z}");
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
        // 1e1 has no trailing zeros and needs only a scale adjustment.
        assert_eq!(
            f(&mut cx, &"1e1".parse::<Decimal>()?, &n),
            "1e4294967296".parse()?
        );
        assert_eq!(cx.status(), Status::EMPTY);
    }
    Ok(())
}

/// MPFR at 15,000 bits in both directions agrees on each 4097-digit
/// projection. The quantile uses mpmath 1.3.0 at 4250 decimal places.
#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn directed_special_functions_beyond_previous_limits() -> Test {
    let mut cx = Context::new(4097)?;
    let (log, sign) = cx.log_gamma(&Decimal::new(5, 1));
    assert_eq!(sign, 1);
    digits(
        &log,
        4097,
        "57236494292470008707",
        "057879361949982698489129329402",
    );
    assert_eq!(cx.clear_status(), inexact());
    digits(
        &-cx.digamma(&Decimal::ONE),
        4097,
        "57721566490153286060",
        "691859936712201321501448014242",
    );
    assert_eq!(cx.clear_status(), inexact());
    digits(
        &cx.erf(&Decimal::ONE),
        4097,
        "84270079294971486934",
        "357950745253368408439552165985",
    );
    assert_eq!(cx.clear_status(), inexact());
    digits(
        &cx.normal_pdf(&Decimal::ZERO),
        4097,
        "39894228040143267793",
        "767326141782826044816732189736",
    );
    assert_eq!(cx.clear_status(), inexact());
    let mut inv = Context::new(1025)?;
    digits(
        &inv.normal_inv(&Decimal::new(75, 2)),
        1025,
        "67448975019608174320",
        "683815390574104894103878062962",
    );
    assert_eq!(inv.clear_status(), inexact());
    Ok(())
}

/// Exercise the general Stirling series separately from the half-integer shortcut.
#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn gamma_series_above_4096() -> Test {
    let mut cx = Context::new(4097)?;
    digits(
        &cx.gamma(&Decimal::new(125, 2)),
        4097,
        "90640247705547707798",
        "337556290635086416463454624799",
    );
    assert_eq!(cx.status(), inexact());
    Ok(())
}

/// mpmath 1.3.0 at 1600 places. Exercise both signs of the split recurrence.
#[test]
fn split_odd_series() -> Test {
    let mut cx = Context::new(1500)?;
    digits(
        &cx.atan2(&Decimal::ONE, &Decimal::from(2)),
        1500,
        "46364760900080611621",
        "732593752734891484156866315007",
    );
    assert_eq!(cx.clear_status(), inexact());
    digits(
        &cx.ln_1p(&Decimal::new(25, 2)),
        1500,
        "22314355131420975576",
        "475389112124911320588751434846",
    );
    assert_eq!(cx.status(), inexact());
    Ok(())
}
