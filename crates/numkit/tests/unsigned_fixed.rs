//! Full-width unsigned decimal storage, checked arithmetic and conversion.

use numkit::{
    Bid64, Conversion, ConversionError, DecimalConvert, Dpd256, Fixed64, Fixed128, Fixed256,
    Rounding, UFixed64, UFixed128,
};

const HALF: Rounding = Rounding::HalfEven;
const MODES: [Rounding; 10] = [
    HALF,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn constant_expressions() {
    type Balance = UFixed128<18>;
    type Cents = UFixed64<2>;
    const MAX: Result<Balance, ConversionError> =
        Balance::const_parse_exact("340282366920938463463.374607431768211455");
    const SHARE: Result<Balance, ConversionError> = Balance::MAX.checked_mul_div_to(
        UFixed128::<0>::from_raw(2),
        UFixed128::<0>::from_raw(3),
        HALF,
    );
    const CROSS: Result<Balance, ConversionError> =
        Balance::const_from_exact(Cents::MAX.const_operand());
    const BACK: Result<Cents, ConversionError> =
        Cents::const_from_rounded(UFixed128::<3>::from_raw(125).const_operand(), HALF);
    const TINY: Result<Cents, ConversionError> =
        UFixed64::<{ i16::MAX }>::MAX.checked_rescale(Rounding::Ceiling);
    const NEGATIVE: Result<Cents, ConversionError> =
        Cents::const_parse_round("-0.0001", Rounding::Down);
    assert_eq!(MAX, Ok(Balance::MAX));
    assert_eq!(SHARE, Ok(Balance::from_raw((u128::MAX / 3) * 2)));
    assert_eq!(
        CROSS,
        Ok(Balance::from_raw(u128::from(u64::MAX) * 10_u128.pow(16)))
    );
    assert_eq!(BACK, Ok(Cents::from_raw(12)));
    assert_eq!(TINY, Ok(Cents::from_raw(1)));
    assert_eq!(NEGATIVE, Err(ConversionError::Range));
}

#[test]
fn storage_and_conversions() -> Result<(), Box<dyn std::error::Error>> {
    type Small = UFixed64<0>;
    type Large = UFixed128<0>;
    assert_eq!(size_of::<Small>(), 8);
    assert_eq!(size_of::<Large>(), 16);
    assert_eq!(Small::try_from(u64::MAX)?, Small::MAX);
    assert_eq!(Large::try_from(u128::MAX)?, Large::MAX);
    assert_eq!(Small::try_from(-1), Err(ConversionError::Range));
    assert_eq!(Large::try_from(i128::MIN), Err(ConversionError::Range));
    assert_eq!(u128::try_from(Large::MAX)?, u128::MAX);
    assert_eq!(i128::try_from(Large::MAX), Err(ConversionError::Range));
    assert_eq!(u64::try_from(UFixed64::<-2>::from_raw(3))?, 300);
    assert_eq!(UFixed64::<-2>::try_from(301), Err(ConversionError::Inexact));
    assert_eq!(Small::MAX.to_string(), u64::MAX.to_string());
    assert_eq!(Large::MAX.to_string(), u128::MAX.to_string());
    assert_eq!(Small::MAX.to_f64(), Conversion::Inexact(u64::MAX as f64));
    assert_eq!(
        Large::from_raw(1 << 127).to_f32(),
        Conversion::Exact((1_u128 << 127) as f32)
    );

    let wide = Fixed256::<0>::try_from_exact(&Large::MAX)?;
    assert_eq!(wide.raw(), [u64::MAX, u64::MAX, 0, 0]);
    assert_eq!(Large::try_from_exact(&wide)?, Large::MAX);
    let ieee = Dpd256::try_from_exact(&Large::MAX)?;
    assert_eq!(Large::try_from_exact(&ieee)?, Large::MAX);
    assert_eq!(
        Fixed64::<0>::try_from_exact(&Small::MAX),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Fixed128::<0>::try_from_exact(&Large::MAX),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Small::try_from_exact(&Large::from_raw(1 << 64)),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn reject_negative_before_rounding() -> Result<(), Box<dyn std::error::Error>> {
    type T = UFixed128<2>;
    let negative = Fixed256::<10>::from_i128(-1);
    let zero = "-0.00".parse::<Bid64>()?;
    assert_eq!(T::try_from_exact(&zero)?, T::ZERO);
    assert_eq!(T::parse_exact("-0.00")?, T::ZERO);
    assert_eq!(T::parse_quantum("-0.00"), Err(ConversionError::Inexact));
    assert_eq!(T::parse_quantum("0.0"), Err(ConversionError::Inexact));
    assert_eq!(T::parse_quantum("0.00")?, T::ZERO);
    assert_eq!(T::parse_exact("--1"), Err(ConversionError::Invalid));
    assert_eq!(T::parse_exact("-inf"), Err(ConversionError::NonFinite));
    assert_eq!(
        T::try_from_exact(&Dpd256::NAN),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(T::try_from_exact(&negative), Err(ConversionError::Range));
    for mode in MODES {
        assert_eq!(
            T::parse_round("-1e-9999", mode),
            Err(ConversionError::Range)
        );
        assert_eq!(
            T::try_from_rounded(&negative, mode),
            Err(ConversionError::Range)
        );
        assert_eq!(
            T::const_from_rounded(negative.const_operand(), mode),
            Err(ConversionError::Range)
        );
    }
    Ok(())
}

#[test]
fn carry_and_loss() {
    macro_rules! boundary {
        ($ty:ident, $word:ty) => {{
            type T = $ty<0>;
            let max = T::MAX;
            let one = T::from_raw(1);
            let two = T::from_raw(2);
            assert_eq!(
                T::from_raw(1 << (<$word>::BITS - 1)).checked_mul(two, HALF),
                Err(ConversionError::Range)
            );
            assert_eq!(max.checked_add(one), Err(ConversionError::Range));
            assert_eq!(one.checked_sub(two), Err(ConversionError::Range));
            assert_eq!(max.checked_sub(max), Ok(T::ZERO));
            assert_eq!(max.checked_mul_exact(one), Ok(max));
            assert_eq!(max.checked_div_exact(one), Ok(max));
            assert_eq!(max.checked_div_exact(two), Err(ConversionError::Inexact));
            assert_eq!(max.checked_rem(two), Ok(one));
            assert_eq!(
                max.checked_rem(T::ZERO),
                Err(ConversionError::DivisionByZero)
            );
            assert_eq!(
                max.checked_div(T::ZERO, HALF),
                Err(ConversionError::DivisionByZero)
            );
            assert_eq!(max.checked_mul_div_to(max, max, HALF), Ok(max));
            assert_eq!(
                max.checked_round_to_increment(two, HALF),
                Err(ConversionError::Range)
            );
            assert_eq!(T::parse_round(&format!("{max}.49"), HALF), Ok(max));
            assert_eq!(
                T::parse_exact(&format!("{max}.5")),
                Err(ConversionError::Inexact)
            );
            assert_eq!(
                T::parse_round(&format!("{max}.5"), HALF),
                Err(ConversionError::Range)
            );
            assert_eq!(
                T::parse_round(&format!("{max}.5"), Rounding::HalfDown),
                Ok(max)
            );
            assert_eq!(max.checked_rescale::<1>(HALF), Err(ConversionError::Range));
            let half = $ty::<1>::from_raw(5);
            assert_eq!(half.checked_mul_exact(half), Err(ConversionError::Inexact));
            assert_eq!(half.rescale_exact::<0>(), Err(ConversionError::Inexact));
            assert_eq!(half.checked_rescale::<0>(HALF), Ok(T::ZERO));
            assert_eq!(half.checked_rescale::<0>(Rounding::Ceiling), Ok(one));
            let tiny = $ty::<{ i16::MAX }>::MAX;
            let huge = $ty::<{ i16::MIN }>::MAX;
            assert_eq!(tiny.rescale_exact::<0>(), Err(ConversionError::Inexact));
            assert_eq!(huge.rescale_exact::<0>(), Err(ConversionError::Range));
            assert_eq!(tiny.checked_div_to(huge, HALF), Ok(T::ZERO));
            assert_eq!(tiny.checked_div_to(huge, Rounding::Up), Ok(one));
        }};
    }
    boundary!(UFixed64, u64);
    boundary!(UFixed128, u128);
}

#[test]
fn product_carry_at_half_a_unit_above_max() {
    // 2^65 - 1 is divisible by 2^13 - 1 and 2^129 - 1 by 2^3 - 1.
    // Form (2 * MAX + 1) / 2 without overflowing the input words.
    macro_rules! tie {
        ($ty:ident, $factor:literal) => {{
            type T = $ty<0>;
            let a = T::from_raw(2 * (T::MAX.raw() / $factor) + 1);
            let b = T::from_raw($factor);
            let two = T::from_raw(2);
            assert_eq!(a.checked_mul_div_to(b, two, Rounding::HalfDown), Ok(T::MAX));
            assert_eq!(
                a.checked_mul_div_to::<0, 0, 0>(b, two, HALF),
                Err(ConversionError::Range)
            );
        }};
    }
    tie!(UFixed64, 8191);
    tie!(UFixed128, 7);
}

#[test]
fn mixed_scales_round_only_once() -> Result<(), ConversionError> {
    let units = "1.004".parse::<UFixed64<3>>()?;
    let price = "1.2300".parse::<UFixed64<4>>()?;
    let cents: UFixed64<2> = units.checked_mul_to(price, HALF)?;
    let mills: UFixed64<3> = units.checked_mul_to(price, HALF)?;
    assert_eq!(cents.raw(), 123);
    assert_eq!(mills.checked_rescale::<2>(HALF)?.raw(), 124);

    // Aligning the divisor puts it beyond the word but below twice the dividend.
    let d = UFixed64::<-1>::from_raw(2_000_000_000_000_000_000);
    assert_eq!(
        UFixed64::<0>::MAX.checked_div_to::<-1, 0>(d, HALF)?.raw(),
        1
    );
    let d = UFixed128::<-1>::from_raw(4 * 10_u128.pow(37));
    assert_eq!(
        UFixed128::<0>::MAX.checked_div_to::<-1, 0>(d, HALF)?.raw(),
        1
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_precision_conversion() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::Decimal;

    type Balance = UFixed128<18>;
    let expanded = Decimal::from(Balance::MAX);
    assert_eq!(expanded.scale(), 18);
    assert_eq!(Balance::try_from(&expanded)?, Balance::MAX);
    let near = format!("{expanded}4999999999999999999999999999999").parse::<Decimal>()?;
    assert_eq!(Balance::try_from(&near), Err(ConversionError::Inexact));
    assert_eq!(Balance::try_from_rounded(&near, HALF)?, Balance::MAX);
    assert_eq!(
        Balance::round_from(&near, Rounding::Ceiling),
        Err(ConversionError::Range)
    );
    let negative = "-12345678901234567890123456789012345678901234567890e-100".parse::<Decimal>()?;
    assert_eq!(
        Balance::round_from(&negative, Rounding::Down),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Balance::try_from(&Decimal::NEG_INFINITY),
        Err(ConversionError::NonFinite)
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn independent_integer_reference() {
    use num_bigint::BigUint;

    // Compare twice the remainder with the divisor before any narrowing.
    fn rounded(n: &BigUint, d: &BigUint, mode: Rounding) -> Result<u128, ConversionError> {
        let q = u128::try_from(n / d).map_err(|_| ConversionError::Range)?;
        let r = n % d;
        if r == BigUint::default() {
            return Ok(q);
        }
        let twice = r * 2u8;
        let up = match mode {
            Rounding::Down | Rounding::Floor => false,
            Rounding::Up | Rounding::Ceiling => true,
            Rounding::HalfEven => twice > *d || (twice == *d && q % 2 != 0),
            Rounding::HalfUp | Rounding::HalfCeiling => twice >= *d,
            Rounding::HalfDown | Rounding::HalfFloor => twice > *d,
            Rounding::ZeroFiveUp => q.is_multiple_of(5),
        };
        q.checked_add(u128::from(up)).ok_or(ConversionError::Range)
    }

    type T = UFixed128<18>;
    let unit = 10u128.pow(18);
    let scale = BigUint::from(unit);
    let samples = [
        0,
        1,
        5,
        15,
        unit / 2,
        unit,
        unit + 1,
        3 * unit,
        (1 << 127) - 1,
        1 << 127,
        u128::MAX - 1,
        u128::MAX,
    ];
    for a in samples {
        for b in samples.into_iter().filter(|&b| b != 0) {
            let x = T::from_raw(a);
            let y = T::from_raw(b);
            let num = BigUint::from(a);
            let den = BigUint::from(b);
            let full = &num * &den;
            for mode in MODES {
                assert_eq!(
                    x.checked_mul(y, mode).map(T::raw),
                    rounded(&full, &scale, mode)
                );
                assert_eq!(
                    x.checked_div(y, mode).map(T::raw),
                    rounded(&(&num * &scale), &den, mode)
                );
                assert_eq!(
                    x.checked_mul_div_to(y, T::MAX, mode).map(T::raw),
                    rounded(&full, &BigUint::from(u128::MAX), mode)
                );
            }
        }
    }
}
