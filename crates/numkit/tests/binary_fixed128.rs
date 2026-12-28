//! 128-bit Q endpoints and independent 512-bit integer references.

use numkit::{
    ConversionError::{self, DivisionByZero, Inexact, Range},
    Fixed256, Rational256, Rounding,
    Rounding::{
        Ceiling, Down, Floor, HalfCeiling, HalfDown, HalfEven, HalfFloor, HalfUp, Up, ZeroFiveUp,
    },
    Status,
    binary_fixed::{FractionalBits128, Q64, Q128, UQ64, UQ128},
};
use ruint::aliases::U512;

const MODES: [Rounding; 10] = [
    Ceiling,
    Down,
    Floor,
    HalfCeiling,
    HalfDown,
    HalfEven,
    HalfFloor,
    HalfUp,
    Up,
    ZeroFiveUp,
];

#[test]
fn endpoints_and_word_conversions() -> Result<(), ConversionError> {
    type S = Q128<0>;
    type U = UQ128<0>;
    assert_eq!(size_of::<S>(), 16);
    assert_eq!(size_of::<U>(), 16);
    assert_eq!(S::MIN.checked_neg(), Err(Range));
    assert_eq!(S::MAX.checked_neg()?.raw(), -i128::MAX);
    assert_eq!(S::MIN.checked_add(S::MAX)?.raw(), -1);
    assert_eq!(S::MIN.checked_sub(S::from_raw(1)), Err(Range));
    assert_eq!(U::MIN.checked_sub(U::MAX), Err(Range));
    assert_eq!(U::MAX.checked_add(U::from_raw(1)), Err(Range));
    assert_eq!(U::MAX.checked_mul(U::from_raw(1), Up)?, U::MAX);
    assert_eq!(U::MAX.checked_mul(U::from_raw(2), Down), Err(Range));
    assert_eq!(S::MIN.checked_mul(S::from_raw(-1), Down), Err(Range));
    assert_eq!(S::MIN.checked_div(S::from_raw(-1), Up), Err(Range));
    assert_eq!(S::MIN.checked_div(S::MIN, Ceiling)?.raw(), 1);
    assert_eq!(U::ZERO.checked_div(U::ZERO, Down), Err(DivisionByZero));
    assert_eq!(S::MIN.checked_div(S::ZERO, Down), Err(DivisionByZero));
    assert_eq!(Q64::try_from(S::from(Q64::MIN))?, Q64::MIN);
    assert_eq!(UQ64::try_from(U::from(UQ64::MAX))?, UQ64::MAX);
    assert_eq!(Q64::try_from(S::MIN), Err(Range));
    assert_eq!(UQ64::try_from(U::MAX), Err(Range));
    Ok(())
}

#[test]
fn full_width_shifts_and_ties() -> Result<(), ConversionError> {
    type S = Q128<128>;
    type U = UQ128<128>;
    const PRODUCT: Result<U, ConversionError> = U::MAX.checked_mul(U::MAX, HalfEven);
    const QUOTIENT: Result<U, ConversionError> = U::from_raw(1 << 127).checked_div(U::MAX, Up);
    const SHIFT: Result<Q128<0>, ConversionError> = S::MIN.checked_rescale(HalfFloor);
    assert_eq!(PRODUCT?.raw(), u128::MAX - 1);
    assert_eq!(QUOTIENT?.raw(), (1 << 127) + 1);
    assert_eq!(SHIFT?.raw(), -1);
    assert_eq!(S::MIN.checked_mul(S::MIN, Up)?.raw(), 1 << 126);
    assert_eq!(S::MIN.checked_rescale::<0>(HalfEven)?.raw(), 0);
    assert_eq!(S::MIN.rescale_exact::<0>(), Err(Inexact));
    assert_eq!(S::MIN.rescale_exact::<1>()?.raw(), -1);
    assert_eq!(U::MAX.checked_div(U::MAX, Down), Err(Range));
    assert_eq!(U::MAX.checked_rescale::<0>(HalfEven)?.raw(), 1);
    assert_eq!(UQ128::<0>::ZERO.rescale_exact::<128>()?, U::ZERO);
    assert_eq!(UQ128::<0>::from_raw(1).rescale_exact::<128>(), Err(Range));
    assert_eq!(Q128::<0>::from_raw(-1).rescale_exact::<127>()?, Q128::MIN);
    assert_eq!(Q128::<0>::from_raw(1).rescale_exact::<127>(), Err(Range));

    // In raw units the product is i128::MAX + 1/2.
    let a = Q128::<1>::from_raw((u128::MAX / 3) as i128);
    let b = Q128::from_raw(3);
    assert_eq!(a.checked_mul(b, HalfDown)?, Q128::MAX);
    assert_eq!(a.checked_mul(b, HalfEven), Err(Range));
    assert_eq!(a.checked_mul(b.checked_neg()?, HalfEven)?, Q128::MIN);
    Ok(())
}

#[test]
fn rational_edges() -> Result<(), ConversionError> {
    type U = UQ128<128>;
    type S = Q128<128>;
    let flags = Status::INEXACT | Status::ROUNDED;
    assert_eq!(
        Rational256::from(UQ128::<0>::MAX),
        Rational256::from_integer(Fixed256::from_raw([u64::MAX, u64::MAX, 0, 0]))
    );
    assert_eq!(
        Rational256::from(S::MIN),
        Rational256::new(Fixed256::from_i128(-1), [2, 0, 0, 0])?
    );
    assert_eq!(
        Rational256::from(U::from_raw(1)),
        Rational256::new(Fixed256::from_i128(1), [0, 0, 1, 0])?
    );
    // 1 - 2^-129 is halfway between U::MAX and raw word 2^128.
    let top = Fixed256::from_raw([u64::MAX, u64::MAX, 1, 0]);
    let x = Rational256::new(top, [0, 0, 2, 0])?;
    assert_eq!(U::from_rational_round(x, HalfDown)?, (U::MAX, flags));
    assert_eq!(U::from_rational_round(x, HalfEven), Err(Range));
    assert_eq!(U::from_rational_round(x, ZeroFiveUp)?, (U::MAX, flags));
    let tiny = Rational256::new(Fixed256::from_i128(-1), [u64::MAX; 4])?;
    assert_eq!(U::from_rational_round(tiny, Ceiling)?, (U::ZERO, flags));
    assert_eq!(U::from_rational_round(tiny, Floor), Err(Range));
    assert_eq!(U::from_rational_exact(tiny), Err(Inexact));
    let near_min = Rational256::new(Fixed256::MIN, [u64::MAX; 4])?;
    assert_eq!(S::from_rational_round(near_min, HalfEven)?, (S::MIN, flags));
    assert_eq!(S::from_rational_round(near_min, Floor), Err(Range));
    assert_eq!(
        S::from_rational_exact(Rational256::from_integer(Fixed256::MIN)),
        Err(Range)
    );
    Ok(())
}

// All test numerators and remainders have fewer than 512 bits. Double
// the remainder directly and implement the tie rules independently.
fn reference(
    n: U512,
    d: U512,
    neg: bool,
    mode: Rounding,
    signed: bool,
) -> Result<(u128, Status), ConversionError> {
    if d.is_zero() {
        return Err(DivisionByZero);
    }
    let q = n / d;
    let r = n % d;
    let twice = r + r;
    let inc = !r.is_zero()
        && match mode {
            Down => false,
            Up => true,
            Floor => neg,
            Ceiling => !neg,
            HalfUp => twice >= d,
            HalfDown => twice > d,
            HalfCeiling => twice > d || (!neg && twice == d),
            HalfFloor => twice > d || (neg && twice == d),
            HalfEven => twice > d || (q.bit(0) && twice == d),
            ZeroFiveUp => !q.bit(0),
        };
    let q = if inc { q + U512::ONE } else { q };
    let bound = match (signed, neg) {
        (false, false) => u128::MAX,
        (false, true) => 0,
        (true, true) => 1 << 127,
        (true, false) => i128::MAX as u128,
    };
    if q > U512::from(bound) {
        return Err(Range);
    }
    let magnitude = q.to::<u128>();
    let flags = if r.is_zero() {
        Status::EMPTY
    } else {
        Status::INEXACT | Status::ROUNDED
    };
    Ok((
        if neg {
            magnitude.wrapping_neg()
        } else {
            magnitude
        },
        flags,
    ))
}

fn sample(seed: &mut u128) -> u128 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed
}

fn check_arithmetic<const F: u8, const G: u8>()
where
    (): FractionalBits128<F> + FractionalBits128<G>,
{
    let mut seed = 0x75f4_c338_d96e_754e_4e8b_d6e5_4928_0bb7u128;
    for j in 0..64 {
        let (a, b) = match j {
            0 => (0, 0),
            1 => (1 << 127, u128::MAX),
            2 => (u128::MAX, u128::MAX),
            3 => (5, 1),
            4 => ((-5i128) as u128, 4),
            5 => (3, 1 << 127),
            6 => (1, 1 << 127),
            7 => (1 << 127, 1 << 127),
            _ => (sample(&mut seed), sample(&mut seed)),
        };
        let x = UQ128::<F>::from_raw(a);
        let y = UQ128::<F>::from_raw(b);
        let u = Q128::<F>::from_raw(a as i128);
        let v = Q128::<F>::from_raw(b as i128);
        let (p, q) = (U512::from(a), U512::from(b));
        let (s, t) = (
            U512::from(u.raw().unsigned_abs()),
            U512::from(v.raw().unsigned_abs()),
        );
        let sign = (u.raw() < 0) != (v.raw() < 0);
        let den = U512::ONE << usize::from(F);
        for mode in MODES {
            let unsigned = |n, d| reference(n, d, false, mode, false).map(|r| r.0);
            let signed = |n, d, neg| reference(n, d, neg, mode, true).map(|r| r.0 as i128);
            assert_eq!(x.checked_mul(y, mode).map(UQ128::raw), unsigned(p * q, den));
            assert_eq!(
                u.checked_mul(v, mode).map(Q128::raw),
                signed(s * t, den, sign)
            );
            assert_eq!(x.checked_div(y, mode).map(UQ128::raw), unsigned(p * den, q));
            assert_eq!(
                u.checked_div(v, mode).map(Q128::raw),
                signed(s * den, t, sign)
            );
            assert_eq!(
                x.checked_rescale::<G>(mode).map(UQ128::raw),
                unsigned(p << usize::from(G), den)
            );
            assert_eq!(
                u.checked_rescale::<G>(mode).map(Q128::raw),
                signed(s << usize::from(G), den, u.raw() < 0)
            );
        }
        assert_eq!(Q128::try_from(Rational256::from(u)), Ok(u));
        assert_eq!(UQ128::try_from(Rational256::from(x)), Ok(x));
    }
}

#[test]
fn arithmetic_matches_double_width_integer_reference() {
    check_arithmetic::<0, 128>();
    check_arithmetic::<1, 0>();
    check_arithmetic::<63, 64>();
    check_arithmetic::<64, 63>();
    check_arithmetic::<65, 1>();
    check_arithmetic::<96, 97>();
    check_arithmetic::<127, 128>();
    check_arithmetic::<128, 0>();
}

fn check_fraction<const F: u8>(x: Rational256, n: U512, d: U512, neg: bool)
where
    (): FractionalBits128<F>,
{
    let scaled = n << usize::from(F);
    for mode in MODES {
        assert_eq!(
            Q128::<F>::from_rational_round(x, mode).map(|(v, s)| (v.raw() as u128, s)),
            reference(scaled, d, neg, mode, true)
        );
        assert_eq!(
            UQ128::<F>::from_rational_round(x, mode).map(|(v, s)| (v.raw(), s)),
            reference(scaled, d, neg, mode, false)
        );
    }
}

#[test]
fn wide_rational_numerators() -> Result<(), ConversionError> {
    let mut seed = 0x4413_a5f0_30aa_a211_6107_2201_aa71_945d;
    for j in 0..128 {
        let [a, b, c, d] = core::array::from_fn(|_| sample(&mut seed) as u64);
        let [e, f, g, h] = core::array::from_fn(|_| sample(&mut seed) as u64);
        let d = d >> 1;
        let h = h | (1 << 63);
        let pos = Fixed256::from_raw([a, b, c, d]);
        let neg = j % 2 == 0;
        let x = Rational256::new(if neg { -pos } else { pos }, [e, f, g, h])?;
        let n = U512::from_limbs([a, b, c, d, 0, 0, 0, 0]);
        let denominator = U512::from_limbs([e, f, g, h, 0, 0, 0, 0]);
        check_fraction::<0>(x, n, denominator, neg);
        check_fraction::<65>(x, n, denominator, neg);
        check_fraction::<128>(x, n, denominator, neg);
    }
    Ok(())
}
