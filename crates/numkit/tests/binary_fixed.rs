//! Boundary and exact rational checks for 64-bit Q formats.

use numkit::{
    ConversionError::{self, DivisionByZero, Inexact, Range},
    Rational128,
    Rounding::{
        Ceiling, Down, Floor, HalfCeiling, HalfDown, HalfEven, HalfFloor, HalfUp, Up, ZeroFiveUp,
    },
    Status,
    binary_fixed::{FractionalBits, Q64, UQ64},
};

#[test]
fn raw_words_and_checked_sums() {
    type S = Q64<16>;
    type U = UQ64<16>;
    assert_eq!(size_of::<S>(), size_of::<i64>());
    assert_eq!(size_of::<U>(), size_of::<u64>());
    assert_eq!(S::FRAC_BITS, 16);
    assert_eq!(S::MIN.checked_neg(), Err(Range));
    assert_eq!(S::MAX.checked_neg(), Ok(S::from_raw(i64::MIN + 1)));
    assert_eq!(S::MAX.checked_add(S::from_raw(1)), Err(Range));
    assert_eq!(S::MIN.checked_sub(S::from_raw(1)), Err(Range));
    assert_eq!(S::MAX.checked_add(S::MIN), Ok(S::from_raw(-1)));
    let top = U::from_raw(1 << 63);
    assert_eq!(top.checked_add(top), Err(Range));
    assert_eq!(U::MAX.checked_sub(top), Ok(U::from_raw((1 << 63) - 1)));
    assert_eq!(U::ZERO.checked_sub(top), Err(Range));
}

#[test]
fn full_width_products_and_quotients() {
    type U = UQ64<64>;
    const PRODUCT: Result<U, ConversionError> = U::MAX.checked_mul(U::MAX, HalfEven);
    // (2^64 - 1)^2 / 2^64 = 2^64 - 2 + 2^-64 in raw units.
    assert_eq!(PRODUCT, Ok(U::from_raw(u64::MAX - 1)));
    assert_eq!(U::MAX.checked_mul(U::MAX, Ceiling), Ok(U::MAX));
    assert_eq!(U::MAX.checked_div(U::MAX, Down), Err(Range));
    assert_eq!(U::MAX.checked_div(U::from_raw(1), Down), Err(Range));
    let half = U::from_raw(1 << 63);
    assert_eq!(
        half.checked_div(U::MAX, Ceiling),
        Ok(U::from_raw((1 << 63) + 1))
    );
    assert_eq!(half.checked_div(U::MAX, Floor), Ok(half));
    assert_eq!(U::ZERO.checked_div(U::ZERO, Down), Err(DivisionByZero));

    type I = Q64<0>;
    let neg_one = I::from_raw(-1);
    assert_eq!(I::MIN.checked_mul(neg_one, Down), Err(Range));
    assert_eq!(I::MIN.checked_div(neg_one, Down), Err(Range));
    assert_eq!(I::MIN.checked_div(I::MIN, Down), Ok(I::from_raw(1)));
    assert_eq!(I::MIN.checked_div(I::ZERO, Up), Err(DivisionByZero));
    let min = Q64::<64>::MIN;
    assert_eq!(min.checked_mul(min, HalfEven), Ok(Q64::from_raw(1 << 62)));
}

#[test]
fn halfway_products_and_quotients() {
    type S = Q64<1>;
    for (mode, pos, neg) in [
        (HalfEven, 2, -2),
        (HalfUp, 3, -3),
        (HalfDown, 2, -2),
        (HalfCeiling, 3, -2),
        (HalfFloor, 2, -3),
        (Down, 2, -2),
        (Up, 3, -3),
        (Ceiling, 3, -2),
        (Floor, 2, -3),
        (ZeroFiveUp, 3, -3),
    ] {
        for (raw, want) in [(5, pos), (-5, neg)] {
            let x = S::from_raw(raw);
            assert_eq!(x.checked_mul(S::from_raw(1), mode), Ok(S::from_raw(want)));
            assert_eq!(x.checked_div(S::from_raw(4), mode), Ok(S::from_raw(want)));
        }
    }
    let half = S::from_raw(1);
    assert_eq!(
        S::from_raw(-11).checked_mul(half, ZeroFiveUp),
        Ok(S::from_raw(-5))
    );
    assert_eq!(
        S::from_raw(-3).checked_mul(half, HalfEven),
        Ok(S::from_raw(-2))
    );
    // The exact product is half a unit above i64::MAX.
    let a = S::from_raw(6_148_914_691_236_517_205);
    let b = S::from_raw(3);
    assert_eq!(a.checked_mul(b, Down), Ok(S::MAX));
    assert_eq!(a.checked_mul(b, HalfEven), Err(Range));
    assert_eq!(a.checked_mul(S::from_raw(-3), HalfEven), Ok(S::MIN));
}

#[test]
fn shifts_across_the_entire_word() {
    type S = Q64<64>;
    type I = Q64<0>;
    const HALF: Result<I, ConversionError> = S::MIN.checked_rescale(HalfEven);
    assert_eq!(HALF, Ok(I::ZERO));
    assert_eq!(S::MIN.checked_rescale::<0>(HalfFloor), Ok(I::from_raw(-1)));
    assert_eq!(S::MIN.rescale_exact::<0>(), Err(Inexact));
    assert_eq!(S::ZERO.rescale_exact::<0>(), Ok(I::ZERO));
    assert_eq!(I::from_raw(-1).rescale_exact::<63>(), Ok(Q64::MIN));
    assert_eq!(I::from_raw(1).rescale_exact::<63>(), Err(Range));
    assert_eq!(I::from_raw(-1).rescale_exact::<64>(), Err(Range));
    assert_eq!(I::MIN.rescale_exact::<0>(), Ok(I::MIN));
    let one = UQ64::<0>::from_raw(1);
    assert_eq!(one.rescale_exact::<63>(), Ok(UQ64::from_raw(1 << 63)));
    assert_eq!(one.checked_rescale::<64>(Down), Err(Range));
    assert_eq!(UQ64::<64>::MAX.checked_rescale::<0>(HalfEven), Ok(one));
    assert_eq!(UQ64::<64>::MAX.rescale_exact::<64>(), Ok(UQ64::MAX));
}

#[test]
fn exact_rational_round_trips() -> Result<(), ConversionError> {
    fn check<const F: u8>() -> Result<(), ConversionError>
    where
        (): FractionalBits<F>,
    {
        for raw in [0, 1, 3, 1 << 63, (1 << 63) + 1, u64::MAX] {
            let u = UQ64::<F>::from_raw(raw);
            let x = Rational128::from(u);
            assert_eq!(x, Rational128::new(raw as i128, 1u128 << F)?);
            assert_eq!(UQ64::<F>::try_from(x)?, u);
            let i = Q64::<F>::from_raw(raw as i64);
            let y = Rational128::from(i);
            assert_eq!(y, Rational128::new(raw as i64 as i128, 1u128 << F)?);
            assert_eq!(Q64::<F>::from_rational_round(y, Down)?, (i, Status::EMPTY));
            assert_eq!(Q64::<F>::try_from(y)?, i);
        }
        Ok(())
    }
    check::<0>()?;
    check::<1>()?;
    check::<31>()?;
    check::<63>()?;
    check::<64>()
}

#[test]
fn rational_rounding_handles_wide_numerators() -> Result<(), ConversionError> {
    type S = Q64<64>;
    type U = UQ64<64>;
    let flags = Status::INEXACT | Status::ROUNDED;
    // Each value differs from ±1/2 by less than half a raw unit.
    let near_pos = Rational128::new(i128::MAX, u128::MAX)?;
    let near_neg = Rational128::new(i128::MIN, u128::MAX)?;
    assert_eq!(
        U::from_rational_round(near_pos, HalfEven)?,
        (U::from_raw(1 << 63), flags)
    );
    assert_eq!(S::from_rational_round(near_pos, Down)?, (S::MAX, flags));
    assert_eq!(S::from_rational_round(near_pos, HalfEven), Err(Range));
    assert_eq!(S::from_rational_round(near_neg, HalfEven)?, (S::MIN, flags));
    assert_eq!(S::from_rational_round(near_neg, Floor), Err(Range));
    assert_eq!(
        S::from_rational_round(Rational128::from_integer(i128::MIN), Down),
        Err(Range)
    );
    assert_eq!(U::try_from(Rational128::ONE), Err(Range));
    let third = Rational128::new(1, 3)?;
    assert_eq!(U::try_from(third), Err(Inexact));
    assert_eq!(
        U::from_rational_round(third, HalfEven)?,
        (U::from_raw(u64::MAX / 3), flags)
    );
    let tiny = Rational128::new(-1, u128::MAX)?;
    assert_eq!(U::from_rational_round(tiny, Ceiling)?, (U::ZERO, flags));
    assert_eq!(U::from_rational_round(tiny, Floor), Err(Range));
    Ok(())
}

#[test]
fn wide_ratios_match_integer_division() -> Result<(), ConversionError> {
    use ruint::aliases::U256;
    let mut seed = 0x2_516a_7749_e9ab_u128;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for _ in 0..1024 {
        let n = next() >> 1;
        let d = next() | (1 << 127);
        let fraction = Rational128::new(n as i128, d)?;
        let (a, b) = (U256::from(n) << 64usize, U256::from(d));
        let (q, r) = (a / b, a % b);
        let twice = r + r;
        let nearest = if twice > b || (twice == b && q.bit(0)) {
            q + U256::ONE
        } else {
            q
        };
        for (mode, want) in [(Floor, q), (HalfEven, nearest)] {
            let (v, status) = UQ64::<64>::from_rational_round(fraction, mode)?;
            assert_eq!(U256::from(v.raw()), want);
            assert_eq!(status.is_empty(), r.is_zero());
        }
    }
    Ok(())
}
