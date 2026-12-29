//! Single rounding and flags for fused fixed-point operations.

use numkit::{
    Compact64, ConversionError, DecimalFixed, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, InterchangeContext, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

type Test = Result<(), ConversionError>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn rational_midpoints_in_all_formats() -> Test {
    // In units of the output quantum the exact result has magnitude
    // ((n+3)*100 + k) / 100 - 3 = n + k/100. Rounding the product
    // first gives the wrong parity at both half-even ties.
    fn check<T: DecimalFixed + core::fmt::Debug>(
        at: impl Fn(i128) -> Result<T, ConversionError>,
        hundredth: T,
    ) -> Test {
        for n in [2, 5] {
            for k in [49, 50, 51] {
                for sign in [-1, 1] {
                    let x = at(sign * ((n + 3) * 100 + k))?;
                    let z = at(-sign * 3)?;
                    // For a pair of products, compensate a one-unit
                    // decrement by subtracting 299 instead of 300.
                    let a = at(sign * ((n + 3) * 100 + k - 1))?;
                    let b = at(-sign * 299)?;
                    let d = at(sign * 299)?;
                    for mode in MODES {
                        let up = match mode {
                            Rounding::HalfEven => k > 50 || k == 50 && n == 5,
                            Rounding::HalfUp => k >= 50,
                            Rounding::HalfDown => k > 50,
                            Rounding::HalfCeiling => k > 50 || k == 50 && sign > 0,
                            Rounding::HalfFloor => k > 50 || k == 50 && sign < 0,
                            Rounding::Up => true,
                            Rounding::Down => false,
                            Rounding::Floor => sign < 0,
                            Rounding::Ceiling => sign > 0,
                            Rounding::ZeroFiveUp => n == 5,
                        };
                        let want = at(sign * (n + i128::from(up)))?;
                        let mut c = InterchangeContext::new(mode);
                        let got = c.fixed_fma(x, hundredth, z)?;
                        assert_eq!((got, got.scale()), (want, want.scale()));
                        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                        let got = c.fixed_mul_add_mul(a, hundredth, b, hundredth)?;
                        assert_eq!((got, got.scale()), (want, want.scale()));
                        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                        let got = c.fixed_mul_sub_mul(a, hundredth, d, hundredth)?;
                        assert_eq!((got, got.scale()), (want, want.scale()));
                        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
                    }
                }
            }
        }
        Ok(())
    }
    macro_rules! cents {
        ($t:ty) => {
            check::<$t>(|m| format!("{m}e-2").parse(), "0.01".parse()?)?;
        };
    }
    cents!(Fixed32<2>);
    cents!(Fixed64<2>);
    cents!(Fixed96<2>);
    cents!(Fixed128<2>);
    cents!(Fixed256<2>);
    cents!(Numeric<6, 2>);
    check(|m| Compact64::new(m, Compact64::MAX_SCALE), "0.01".parse()?)?;
    check(|m| Scaled96::new(m, i32::MAX), "0.01".parse()?)?;
    check(|m| Ok(Scaled128::new(m, i32::MAX)), "0.01".parse()?)?;
    check(|m| Ok(Scaled256::from_i128(m, i32::MAX)), "0.01".parse()?)?;
    check(
        |m| DotNetDecimal::new(m < 0, m.unsigned_abs(), 28),
        "0.01".parse()?,
    )
}

#[test]
fn wide_product_cancels_to_one_unit() -> Test {
    // (10^76 + 1)(10^76 - 1) - 10^152 = -1.
    let x = Scaled256::parse_quantum(&format!("1{}1", "0".repeat(75)))?;
    let y = Scaled256::parse_quantum(&"9".repeat(76))?;
    let add = Scaled256::from_i128(-1, -152);
    for mode in MODES {
        let mut c = InterchangeContext::new(mode);
        let z = c.fixed_fma(x, y, add)?;
        assert_eq!((z, z.scale()), (Scaled256::from_i128(-1, 0), 0));
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn wide_sticky_borrow_and_zero_coarsening() -> Test {
    let x = Scaled256::parse_quantum(&format!("1{}", "0".repeat(76)))?;
    let at = |last| {
        let mut words = x.raw();
        words[0] += last;
        Scaled256::new(words, -76)
    };
    let below = Scaled256::new(Scaled256::parse_quantum(&"9".repeat(76))?.raw(), -76);
    // Aligning 10^154 with a units zero fills all 512 bits without
    // shrinking. Discard only zeros in the final fit.
    let tens = Scaled256::new(x.raw(), -1);
    let mut c = InterchangeContext::default();
    let z = c.fixed_fma(tens, tens, Scaled256::from_i128(0, 0))?;
    assert_eq!((z.raw(), z.scale()), (x.raw(), -78));
    assert_eq!(c.status(), Status::ROUNDED);
    for mode in MODES {
        let mut c = InterchangeContext::new(mode);
        let fine = |n| Scaled256::from_i128(n, i32::MAX);
        let z = c.fixed_fma(x, x, fine(0))?;
        assert_eq!((z, z.scale()), (at(0), -76));
        assert_eq!(c.clear_status(), Status::ROUNDED);
        let up = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        let down = matches!(
            mode,
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
        );
        assert_eq!(c.fixed_fma(x, x, fine(1))?, at(u64::from(up)));
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        assert_eq!(
            c.fixed_fma(x, x, fine(-1))?,
            if down { below } else { at(0) }
        );
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn overflowing_product_cancels_before_fitting() -> Test {
    let mut c = InterchangeContext::default();
    type I = Fixed32<0>;
    assert_eq!(
        c.fixed_fma(I::MAX, I::from_raw(2), I::from_raw(-i32::MAX))?,
        I::MAX
    );
    assert_eq!(c.fixed_fma(I::MIN, I::from_raw(-1), I::MIN)?, I::ZERO);
    let at = Fixed64::<-3>::from_raw;
    assert_eq!(c.fixed_fma(at(5), at(2), at(1))?, at(10_001));
    assert_eq!(c.status(), Status::EMPTY);
    let four: Fixed256<76> = "4".parse()?;
    assert_eq!(c.fixed_fma(four, "2".parse()?, "-4".parse()?)?, four);
    assert_eq!(c.clear_status(), Status::ROUNDED);
    assert_eq!(
        c.fixed_fma(I::MAX, I::from_raw(2), I::ZERO),
        Err(ConversionError::Range)
    );
    assert_eq!(c.status(), Status::OVERFLOW);
    Ok(())
}

#[test]
fn product_scales_beyond_both_i32_limits() -> Test {
    let huge = |m| Scaled128::new(m, i32::MIN);
    let tiny = |m| Scaled128::new(m, i32::MAX);
    let mut c = InterchangeContext::default();
    let z = c.fixed_fma(huge(1), Scaled128::new(1, -1), huge(-9))?;
    assert_eq!((z.coefficient(), z.scale()), (1, i32::MIN));
    let tenth = Scaled128::new(10, 2);
    let z = c.fixed_fma(tiny(100), tenth, tiny(-10))?;
    assert_eq!((z.coefficient(), z.scale()), (0, i32::MAX));
    assert_eq!(c.status(), Status::EMPTY);
    let z = c.fixed_fma(tiny(100), tenth, tiny(1))?;
    assert_eq!((z.coefficient(), z.scale()), (11, i32::MAX));
    assert_eq!(c.clear_status(), Status::ROUNDED);
    let unit = 10_i128.pow(38);
    for (mode, m) in [(Rounding::Floor, -unit), (Rounding::Ceiling, -unit + 1)] {
        c.rounding = mode;
        let z = c.fixed_fma(tiny(1), tiny(1), Scaled128::new(-1, 0))?;
        assert_eq!((z.coefficient(), z.scale()), (m, 38));
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn compact_window_keeps_a_full_256_bit_product() -> Test {
    // (2^128 - 1)^2 has 78 digits, ending in 025. A distant
    // addend of either sign moves it just off a half-even tie.
    let x = Scaled256::parse_quantum("340282366920938463463374607431768211455")?;
    let lo = Scaled256::parse_quantum(
        "11579208923731619542357098500868790785258941993179868711253083479304959321702",
    )?;
    let mut words = lo.raw();
    let mut c = InterchangeContext::new(Rounding::HalfEven);
    for sign in [-1, 0, 1] {
        if sign > 0 {
            words[0] += 1;
        }
        let z = c.fixed_fma(x, x, Scaled256::from_i128(sign, i32::MAX))?;
        assert_eq!((z.raw(), z.scale()), (words, -1));
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn dotnet_signed_zeros_at_both_scale_limits() -> Test {
    let zero = |neg, s| DotNetDecimal::new(neg, 0, s);
    for mode in MODES {
        let mut c = InterchangeContext::new(mode);
        let floor = mode == Rounding::Floor;
        for (a, b, d) in [(0, 0, 0), (0, 0, 28), (0, 28, 0), (28, 28, 0), (28, 28, 28)] {
            for mask in 0..8 {
                let x = zero(mask & 1 != 0, a)?;
                let y = zero(mask & 2 != 0, b)?;
                let z = zero(mask & 4 != 0, d)?;
                let p = x.is_sign_negative() ^ y.is_sign_negative();
                let neg = if p == z.is_sign_negative() { p } else { floor };
                let want = zero(neg, (a + b).max(d).min(28))?;
                assert_eq!(c.fixed_fma(x, y, z)?.to_bits(), want.to_bits());
                assert_eq!(x.checked_mul_add(y, z, mode)?.to_bits(), want.to_bits());
                for sign in [false, true] {
                    let w = zero(sign, a)?;
                    let pair = |sub| {
                        let q = z.is_sign_negative() ^ sign ^ sub;
                        zero(if p == q { p } else { floor }, (a + b).max(d + a).min(28))
                    };
                    assert_eq!(
                        c.fixed_mul_add_mul(x, y, z, w)?.to_bits(),
                        pair(false)?.to_bits()
                    );
                    assert_eq!(
                        c.fixed_mul_sub_mul(x, y, z, w)?.to_bits(),
                        pair(true)?.to_bits()
                    );
                }
            }
        }
        let x = DotNetDecimal::new(true, 1, 28)?;
        let one = DotNetDecimal::new(false, 10, 1)?;
        let z = DotNetDecimal::new(false, 1, 28)?;
        assert_eq!(
            c.fixed_fma(x, one, z)?.to_bits(),
            zero(floor, 28)?.to_bits()
        );
        assert_eq!(c.status(), Status::EMPTY);
    }
    let mut c = InterchangeContext::new(Rounding::Down);
    let x = DotNetDecimal::new(true, 1, 28)?;
    let z = c.fixed_fma(x, DotNetDecimal::new(false, 1, 28)?, zero(false, 0)?)?;
    assert_eq!(z.to_bits(), zero(true, 28)?.to_bits());
    assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn coefficient_fallback_and_overflow_traps() -> Test {
    let mut c = InterchangeContext::new(Rounding::HalfEven);
    let one = Compact64::new(1, 0)?;
    let a = Compact64::new((1_i128 << 55) - 1, 1)?;
    let z = c.fixed_fma(a, one, Compact64::new(6, 2)?)?;
    assert_eq!((z.coefficient(), z.scale()), (3_602_879_701_896_397, 0));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    let net = |m, s| DotNetDecimal::new(false, m, s);
    let n = DotNetDecimal::MAX_COEFFICIENT;
    // n ends in 5. The nearest tenth overflows, so retry from the
    // exact value n/10 + 0.06, whose fractional part is 0.56.
    let z = c.fixed_fma(net(n, 1)?, net(1, 0)?, net(6, 2)?)?;
    assert_eq!((z.coefficient(), z.scale()), (n / 10 + 1, 0));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    let x = Compact64::MAX;
    let tiny = Compact64::new(1, Compact64::MAX_SCALE)?;
    let y = net(n, 0)?;
    let unit = net(1, 0)?;
    let tick = net(1, 28)?;
    c.rounding = Rounding::Down;
    assert_eq!(c.fixed_fma(x, one, tiny)?, x);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    assert_eq!(c.fixed_fma(y, unit, tick)?, y);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    c.traps = Status::OVERFLOW;
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.fixed_fma(x, one, tiny), Err(ConversionError::Range));
    assert_eq!(c.check(), Err(Status::OVERFLOW));
    assert_eq!(
        c.checked(|w| w.fixed_fma(y, unit, tick)),
        Err(Status::OVERFLOW)
    );
    assert_eq!(
        c.checked(|w| w.fixed_fma(x, one, Compact64::ZERO)),
        Ok(Ok(x))
    );
    // Even the zero addend requests scale 0, finer than the maximum's scale.
    assert_eq!(c.status(), Status::OVERFLOW | Status::ROUNDED);
    c.traps = Status::INEXACT;
    c.rounding = Rounding::Down;
    assert_eq!(
        c.checked(|w| w.fixed_fma(y, unit, tick)),
        Err(Status::INEXACT)
    );
    assert_eq!(
        c.status(),
        Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
    );
    Ok(())
}

#[test]
fn cancellation_and_carry_between_two_full_products() -> Test {
    // t^2 - (t+1)(t-1) = 1 even though neither product fits.
    type F = Fixed256<0>;
    let t: F = format!("1{}", "0".repeat(76)).parse()?;
    let next: F = format!("1{}1", "0".repeat(75)).parse()?;
    let prev: F = "9".repeat(76).parse()?;
    let neg: F = format!("-{}", "9".repeat(76)).parse()?;
    let unit: F = "1".parse()?;
    for mode in MODES {
        let mut c = InterchangeContext::new(mode);
        assert_eq!(c.fixed_mul_sub_mul(t, t, next, prev)?, unit);
        assert_eq!(c.fixed_mul_add_mul(t, t, next, neg)?, unit);
        assert_eq!(c.status(), Status::EMPTY);
        assert_eq!(
            c.fixed_mul_add_mul(t, t, next, prev),
            Err(ConversionError::Range)
        );
        assert_eq!(c.status(), Status::OVERFLOW);
    }
    // The sum of two squared minimum coefficients is 2^511.
    // Dividing by 10^77 still exceeds 2^255−1. At scale −78
    // the discarded fraction begins 0.773488...
    let min = Scaled256::new([0, 0, 0, 1 << 63], 0);
    let want = Scaled256::parse_quantum(
        "6703903964971298549787012499102923063739682910296196688861780721860882015037",
    )?;
    let mut c = InterchangeContext::new(Rounding::HalfEven);
    let z = c.fixed_mul_add_mul(min, min, min, min)?;
    assert_eq!((z.raw(), z.scale()), (want.raw(), -78));
    assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn exact_pair_loses_154_zeros() -> Test {
    // At scale i32::MAX + 154 the coefficients sum to
    // 10^152 + 99*10^150*10^2 = 10^154. Both products are
    // below the smallest stored unit but the sum is exact.
    let at = |n, s| -> Result<_, ConversionError> {
        let m = Scaled256::parse_quantum(&format!("{n}{}", "0".repeat(75)))?;
        Ok(Scaled256::new(m.raw(), s))
    };
    let mut c = InterchangeContext::default();
    let z = c.fixed_mul_add_mul(
        at(10, i32::MAX)?,
        at(10, 154)?,
        at(9, i32::MAX)?,
        at(11, 152)?,
    )?;
    assert_eq!((z.raw(), z.scale()), ([1, 0, 0, 0], i32::MAX));
    assert_eq!(c.status(), Status::ROUNDED);
    Ok(())
}

#[test]
fn opposite_product_scale_limits() -> Test {
    let x = Scaled128::new(1, i32::MIN);
    let t = Scaled128::new(1, i32::MAX);
    let mut c = InterchangeContext::new(Rounding::Floor);
    c.traps = Status::OVERFLOW;
    // Both products lie beyond the coarsest representable scale.
    let z = c.fixed_mul_sub_mul(x, x, x, x)?;
    assert_eq!((z.coefficient(), z.scale()), (0, i32::MIN));
    let z = c.fixed_mul_sub_mul(t, t, t, t)?;
    assert_eq!((z.coefficient(), z.scale()), (0, i32::MAX));
    assert_eq!(c.status(), Status::EMPTY);
    assert_eq!(
        c.checked(|w| w.fixed_mul_sub_mul(x, x, t, t)),
        Err(Status::OVERFLOW)
    );
    assert_eq!(c.clear_status(), Status::OVERFLOW);
    // The product at scale i32::MIN − 1 expands exactly.
    let ten = Scaled128::new(1, -1);
    let z = c.fixed_mul_add_mul(x, ten, x, ten)?;
    assert_eq!((z.coefficient(), z.scale()), (20, i32::MIN));
    assert_eq!(c.status(), Status::EMPTY);
    // Subtract a positive amount beyond the alignment window.
    let z = c.fixed_mul_sub_mul(x, ten, t, t)?;
    assert_eq!(
        (z.coefficient(), z.scale()),
        (10_i128.pow(38) - 1, i32::MIN + 37)
    );
    assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}
