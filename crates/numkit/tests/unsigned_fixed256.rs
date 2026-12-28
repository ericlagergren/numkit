//! Full-width unsigned magnitudes and single rounding across decimal scales.

use numkit::{
    Bid256, Conversion, ConversionError, DecimalConvert, Dpd256, Fixed256,
    Rounding::{self, *},
    UFixed64, UFixed128, UFixed256 as U,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Units = U<0>;

const MAX: &str = "115792089237316195423570985008687907853269984665640564039457584007913129639935";
const MODES: [Rounding; 10] = [
    HalfEven,
    HalfUp,
    HalfDown,
    HalfCeiling,
    HalfFloor,
    Up,
    Down,
    Ceiling,
    Floor,
    ZeroFiveUp,
];

#[test]
fn full_width_and_constants() -> Test {
    use ConversionError::{DivisionByZero, Range};
    const TOP: Units = Units::from_raw([0, 0, 0, 1 << 63]);
    const ONE: Units = Units::from_u128(1);
    const LAST: Result<Units, ConversionError> = Units::const_parse_exact(MAX);
    const SHARE: Result<Units, ConversionError> =
        Units::MAX.const_mul_div_to(Units::MAX, Units::MAX, HalfEven);
    const CROSS: Result<Units, ConversionError> =
        Units::const_from_exact(UFixed128::<0>::MAX.const_operand());
    const BACK: Result<UFixed64<0>, ConversionError> =
        UFixed64::const_from_rounded(TOP.const_operand(), Down);
    assert_eq!(size_of::<Units>(), 32);
    assert_eq!(LAST?, Units::MAX);
    assert_eq!(SHARE?, Units::MAX);
    assert_eq!(CROSS?, Units::from_u128(u128::MAX));
    assert_eq!(BACK, Err(Range));
    assert_eq!(Units::MAX.raw(), [u64::MAX; 4]);
    assert_eq!(Units::MAX.to_string(), MAX);
    assert_eq!(TOP.checked_sub(ONE)?.raw(), Fixed256::<0>::MAX.raw());
    assert!(TOP > TOP.checked_sub(ONE)?);
    assert_eq!(TOP.checked_add(TOP), Err(Range));
    assert_eq!(Units::MAX.checked_add(ONE), Err(Range));
    assert_eq!(Units::ZERO.checked_sub(ONE), Err(Range));
    assert_eq!(Units::MAX.checked_mul(TOP, Floor), Err(Range));
    assert_eq!(Units::MAX.checked_div(TOP, HalfEven)?, Units::from_u128(2));
    assert_eq!(Units::MAX.checked_rem(TOP)?, TOP.checked_sub(ONE)?);
    assert_eq!(TOP.checked_rem(Units::ZERO), Err(DivisionByZero));
    assert_eq!(TOP.checked_div(Units::ZERO, Down), Err(DivisionByZero));
    assert_eq!(
        Units::MAX.checked_round_to_increment(TOP, HalfEven),
        Err(Range)
    );
    assert_eq!(Units::MAX.checked_round_to_increment(TOP, Down)?, TOP);
    assert_eq!(TOP.to_f64(), Conversion::Exact(2_f64.powi(255)));
    assert_eq!(Units::MAX.to_f64(), Conversion::Inexact(2_f64.powi(256)));
    Ok(())
}

#[test]
fn conversions_and_sign() -> Test {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};
    let wide = Units::from_raw([u64::MAX; 4]);
    assert_eq!(Units::try_from(u128::MAX)?, Units::from_u128(u128::MAX));
    assert_eq!(Units::try_from(-1), Err(Range));
    assert_eq!(U::<2>::try_from(11)?, U::from_u128(1100));
    assert_eq!(u64::try_from(U::<-3>::from_u128(45))?, 45_000);
    assert_eq!(u128::try_from(wide), Err(Range));
    assert_eq!(Fixed256::<0>::try_from_exact(&wide), Err(Range));
    assert_eq!(Units::try_from_exact(&Fixed256::<0>::MIN), Err(Range));
    assert_eq!(Units::parse_exact("Infinity"), Err(NonFinite));
    assert_eq!(Units::parse_exact("1..0"), Err(Invalid));
    assert_eq!(Units::parse_exact("-0")?, Units::ZERO);
    assert_eq!(Units::parse_quantum("-0"), Err(Inexact));
    assert_eq!(Units::parse_quantum("1.0"), Err(Inexact));
    assert_eq!(Units::parse_quantum(MAX)?, wide);
    assert_eq!(Bid256::try_from_exact(&wide), Err(Inexact));
    for mode in MODES {
        assert_eq!(Units::parse_round("-1e-999999999", mode), Err(Range));
        let negative = Fixed256::<32767>::from_i128(-1);
        assert_eq!(Units::try_from_rounded(&negative, mode), Err(Range));
        assert_eq!(
            Bid256::try_from_rounded(&wide, mode)?,
            Bid256::parse_round(MAX, mode)?.0
        );
        assert_eq!(
            Dpd256::try_from_rounded(&wide, mode)?,
            Dpd256::parse_round(MAX, mode)?.0
        );
    }
    Ok(())
}

#[test]
fn long_prefix_rounding_and_carry() -> Test {
    use ConversionError::{Inexact, Range};
    const TIE: Result<Units, ConversionError> = Units::const_parse_round(
        "115792089237316195423570985008687907853269984665640564039457584007913129639935.5",
        HalfEven,
    );
    assert_eq!(TIE, Err(Range));
    assert_eq!(Units::parse_exact(&format!("{MAX}.5")), Err(Inexact));
    assert_eq!(
        Units::parse_round(&format!("{MAX}.5"), HalfDown)?,
        Units::MAX
    );
    let below = format!("{MAX}.4{}", "9".repeat(4096));
    assert_eq!(Units::parse_round(&below, HalfEven)?, Units::MAX);
    let even = Units::MAX.checked_sub(Units::from_u128(1))?;
    let tie = format!("{even}.5{}", "0".repeat(4096));
    assert_eq!(Units::parse_round(&tie, HalfEven)?, even);
    assert_eq!(
        Units::parse_round(&format!("{tie}1"), HalfEven)?,
        Units::MAX
    );
    Ok(())
}

#[test]
fn scaled_denominator_beyond_eight_words() -> Test {
    // 2*10^154 exceeds 2^512 but its half is representable.
    type X = U<77>;
    let one = X::parse_exact("1")?;
    let tick = X::from_u128(1);
    let two = Units::from_u128(2);
    for mode in MODES {
        let below = one.checked_sub(tick)?;
        let above = one.checked_add(tick)?;
        for (x, literal) in [(below, "0.49"), (one, "0.5"), (above, "0.51")] {
            let result: Units = x.checked_mul_div_to(one, two, mode)?;
            assert_eq!(result, Units::parse_round(literal, mode)?);
        }
    }
    assert_eq!(
        X::MAX.checked_mul_div_to(X::MAX, two, HalfEven)?,
        Units::from_u128(1)
    );
    assert_eq!(
        X::MAX.checked_mul_div_to(X::MAX, Units::from_u128(3), HalfEven)?,
        Units::ZERO
    );
    assert_eq!(
        X::MAX.checked_mul_div_to(X::MAX, Units::from_u128(3), Up)?,
        Units::from_u128(1)
    );
    Ok(())
}

#[test]
fn extreme_scale_gaps() -> Test {
    use ConversionError::{Inexact, Range};
    type Small = U<{ i16::MAX }>;
    type Large = U<{ i16::MIN }>;
    assert_eq!(Large::MAX.checked_rescale::<32767>(Down), Err(Range));
    assert_eq!(Small::MAX.rescale_exact::<0>(), Err(Inexact));
    assert_eq!(Small::MAX.checked_rescale(Ceiling)?, Large::from_u128(1));
    assert_eq!(
        Small::MAX.checked_mul_to(Small::MAX, HalfEven)?,
        Large::ZERO
    );
    assert_eq!(
        Large::MAX.checked_mul_to::<-32768, 32767>(Large::MAX, Down),
        Err(Range)
    );
    assert_eq!(
        Small::MAX.checked_mul_div_to(Small::MAX, Large::MAX, Up)?,
        Large::from_u128(1)
    );
    assert_eq!(
        Large::MAX.checked_mul_div_to::<-32768, 32767, 32767>(Large::MAX, Small::MAX, Floor),
        Err(Range)
    );
    assert_eq!(
        Large::MAX.checked_mul_div_to(Small::MAX, Large::MAX, Floor)?,
        Small::MAX
    );
    assert_eq!(Small::MAX.to_string().parse::<Small>()?, Small::MAX);
    assert_eq!(Large::MAX.to_string().parse::<Large>()?, Large::MAX);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_precision_guard_and_sign() -> Test {
    use numkit::{
        ConversionError::{NonFinite, Range},
        Decimal,
    };
    assert_eq!(Units::try_from(&Decimal::from(Units::MAX))?, Units::MAX);
    let negative: Decimal = "-1e-999999999".parse()?;
    let infinitesimal: Decimal = "1e-999999999".parse()?;
    let huge: Decimal = "1e999999999".parse()?;
    assert_eq!(Units::round_from(&negative, Down), Err(Range));
    assert_eq!(Units::round_from(&infinitesimal, Up)?, Units::from_u128(1));
    assert_eq!(Units::round_from(&huge, Down), Err(Range));
    assert_eq!(Units::try_from(&"-0".parse::<Decimal>()?)?, Units::ZERO);
    assert_eq!(Units::try_from(&"NaN".parse::<Decimal>()?), Err(NonFinite));
    let below = Units::MAX.checked_sub(Units::from_u128(1))?;
    for base in [Units::MAX, below] {
        for end in ["", "1"] {
            let text = format!("{base}.5{}{end}", "0".repeat(4096));
            let dec = text.parse::<Decimal>()?;
            for mode in MODES {
                assert_eq!(
                    Units::round_from(&dec, mode),
                    Units::parse_round(&text, mode)
                );
            }
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn compare_against_unbounded_integers() {
    use num_bigint::BigUint;

    fn magnitude<const S: i16>(x: U<S>) -> BigUint {
        BigUint::from_bytes_le(&x.raw().map(u64::to_le_bytes).concat())
    }

    fn expected(
        n: &BigUint,
        d: &BigUint,
        places: i32,
        mode: Rounding,
    ) -> Result<BigUint, ConversionError> {
        if d == &BigUint::default() {
            return Err(ConversionError::DivisionByZero);
        }
        let n = n * BigUint::from(10_u8).pow(places.max(0) as u32);
        let d = d * BigUint::from(10_u8).pow((-places).max(0) as u32);
        let mut q = &n / &d;
        let r = &n % &d;
        let twice = &r * 2_u8;
        if r != BigUint::default()
            && match mode {
                Down | Floor => false,
                Up | Ceiling => true,
                HalfEven => twice > d || (twice == d && q.bit(0)),
                HalfUp | HalfCeiling => twice >= d,
                HalfDown | HalfFloor => twice > d,
                ZeroFiveUp => &q % 5_u8 == BigUint::default(),
            }
        {
            q += 1_u8;
        }
        if q.bits() > 256 {
            return Err(ConversionError::Range);
        }
        Ok(q)
    }

    fn check<const A: i16, const B: i16, const C: i16, const OUT: i16>() {
        let mut seed = 0x528e40ada1c9fb9b_u64;
        let mut roll = || {
            core::array::from_fn(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                seed
            })
        };
        let (a, b, c, out) = (i32::from(A), i32::from(B), i32::from(C), i32::from(OUT));
        let one = BigUint::from(1_u8);
        for i in 0..48 {
            let x = U::<A>::from_raw(roll());
            let y = U::<B>::from_raw(roll());
            let z = if i < 8 {
                U::<C>::from_u128(i)
            } else {
                U::<C>::from_raw(roll())
            };
            let (m, n, d) = (magnitude(x), magnitude(y), magnitude(z));
            let product = &m * &n;
            for mode in MODES {
                assert_eq!(
                    x.checked_mul_div_to::<B, C, OUT>(y, z, mode).map(magnitude),
                    expected(&product, &d, out + c - a - b, mode)
                );
                assert_eq!(
                    x.checked_mul_to::<B, OUT>(y, mode).map(magnitude),
                    expected(&product, &one, out - a - b, mode)
                );
                assert_eq!(
                    x.checked_div_to::<C, OUT>(z, mode).map(magnitude),
                    expected(&m, &d, out + c - a, mode)
                );
                assert_eq!(
                    x.checked_rescale::<OUT>(mode).map(magnitude),
                    expected(&m, &one, out - a, mode)
                );
            }
        }
    }
    check::<0, 0, 0, 0>();
    check::<64, 60, 60, 64>();
    check::<18, 60, 6, 0>();
    check::<77, 77, 0, 0>();
    check::<-15, 42, 12, 16>();
    check::<44, -15, 8, 3>();
    check::<-38, -39, 0, 77>();
    check::<77, 78, 0, 0>();
}
