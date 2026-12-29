//! Generic arithmetic on reduced fractions of every width.
#![cfg(test)]

use core::{
    fmt::{Debug, Display},
    ops::Neg,
    str::FromStr,
};
use std::panic::{AssertUnwindSafe, catch_unwind};

use num_traits::{
    Bounded, CheckedAdd, CheckedDiv, CheckedMul, CheckedNeg, CheckedRem, CheckedSub, ConstOne,
    ConstZero, FromPrimitive, Inv, Num, One, Pow, Signed, ToPrimitive, Zero,
};
use numkit::{ConversionError, Rational32, Rational64, Rational128, Rational256};

/// Expand a generic check for every width that the build provides.
macro_rules! every {
    ($name:ident $(($($arg:expr),*))?) => {
        $name::<Rational32>($($($arg),*)?);
        $name::<Rational64>($($($arg),*)?);
        $name::<Rational128>($($($arg),*)?);
        $name::<Rational256>($($($arg),*)?);
        #[cfg(feature = "alloc")]
        $name::<numkit::Rational>($($($arg),*)?);
    };
}

fn parse<T: FromStr<Err = ConversionError>>(s: &str) -> T {
    s.parse().unwrap()
}

fn panics<T>(f: impl FnOnce() -> T) -> bool {
    catch_unwind(AssertUnwindSafe(f)).is_err()
}

fn identities<T: Num + ConstZero + ConstOne + Clone + Debug>() {
    let n = |s| T::from_str_radix(s, 10).ok().unwrap();
    assert_eq!((T::zero(), T::one()), (T::ZERO, T::ONE));
    assert!(T::ZERO.is_zero() && !T::ONE.is_zero());
    assert!(T::ONE.is_one() && !n("-1").is_one() && !T::ZERO.is_one());
    for s in [
        "0",
        "-7/3",
        "2147483647/4294967295",
        "-2147483648/4294967295",
    ] {
        assert_eq!(n(s) + T::ZERO, n(s));
        assert_eq!(T::ONE * n(s), n(s));
    }
    assert!(T::from_str_radix("10", 16).is_err());
    assert!(T::from_str_radix("1/0", 10).is_err());
    assert!(T::from_str_radix("x", 10).is_err());
    assert_eq!(n("6/4"), n("3/2"));
    assert!((n("1/2") - n("1/3")) / n("5/6") == n("1/5"));
    assert!(n("-7/2") % n("2/3") == n("-1/6"));
}

#[test]
fn numbers() {
    every!(identities);
}

fn signs<T: Signed + FromStr<Err = ConversionError> + Clone + Debug>() {
    let n = parse::<T>;
    for (s, abs, sign) in [("-7/3", "7/3", "-1"), ("7/3", "7/3", "1"), ("0", "0", "0")] {
        assert_eq!(n(s).abs(), n(abs));
        assert_eq!(n(s).signum(), n(sign));
        assert_eq!(n(s).is_positive(), sign == "1");
        assert_eq!(n(s).is_negative(), sign == "-1");
    }
    // The magnitude of this minimum needs more than 32 bits, but not its sign.
    let x = n("-2147483648/4294967295");
    assert!(x.is_negative() && !x.is_positive());
    assert_eq!(x.signum(), n("-1"));
    assert_eq!(n("1/3").abs_sub(&n("1/2")), n("0"));
    assert_eq!(n("1/3").abs_sub(&n("1/3")), n("0"));
    assert_eq!(n("1/2").abs_sub(&n("-1/3")), n("5/6"));
}

#[test]
fn signed() {
    every!(signs);
}

fn primitives<
    T: ToPrimitive + FromPrimitive + FromStr<Err = ConversionError> + PartialEq + Debug,
>() {
    let n = parse::<T>;
    for (s, x) in [
        ("29/10", 2.9),
        ("-29/10", -2.9),
        ("-9/10", -0.9),
        ("0", 0.0),
        ("-129", -129.0),
        ("511/2", 255.5),
        ("256", 256.0),
    ] {
        let r = n(s);
        assert_eq!(r.to_i8(), ToPrimitive::to_i8(&x), "{s}");
        assert_eq!(r.to_u8(), ToPrimitive::to_u8(&x), "{s}");
        assert_eq!(r.to_i64(), ToPrimitive::to_i64(&x), "{s}");
        assert_eq!(r.to_u64(), ToPrimitive::to_u64(&x), "{s}");
        assert_eq!(r.to_i128(), ToPrimitive::to_i128(&x), "{s}");
        assert_eq!(r.to_u128(), ToPrimitive::to_u128(&x), "{s}");
        assert_eq!(r.to_f64(), Some(x), "{s}");
        assert_eq!(r.to_f32(), Some(x as f32), "{s}");
    }
    assert_eq!(T::from_i8(-7), Some(n("-7")));
    assert_eq!(T::from_u8(255), Some(n("255")));
    assert_eq!(T::from_i32(i32::MIN), Some(n("-2147483648")));
    // Binary input is exact or absent.
    assert_eq!(T::from_f64(-0.375), Some(n("-3/8")));
    assert_eq!(T::from_f32(0.5), Some(n("1/2")));
    assert_eq!(T::from_f64(-0.0), Some(n("0")));
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(T::from_f64(x), None);
        assert_eq!(T::from_f32(x as f32), None);
    }
}

#[test]
fn primitive_conversions() {
    every!(primitives);
}

#[test]
fn primitive_limits() {
    assert_eq!(<Rational32 as FromPrimitive>::from_i64(1 << 31), None);
    assert_eq!(<Rational32 as FromPrimitive>::from_u32(u32::MAX), None);
    assert_eq!(<Rational64 as FromPrimitive>::from_u64(u64::MAX), None);
    assert_eq!(<Rational128 as FromPrimitive>::from_u128(u128::MAX), None);
    let x = <Rational128 as FromPrimitive>::from_i128(i128::MIN).unwrap();
    assert_eq!(x.to_i128(), Some(i128::MIN));
    assert_eq!((x.to_u128(), x.to_i64()), (None, None));
    let x = <Rational256 as FromPrimitive>::from_u128(u128::MAX).unwrap();
    assert_eq!((x.to_u128(), x.to_i128()), (Some(u128::MAX), None));
    // One tenth in binary needs a 56-bit denominator.
    assert_eq!(<Rational32 as FromPrimitive>::from_f64(0.1), None);
    let x = <Rational64 as FromPrimitive>::from_f64(0.1).unwrap();
    assert_eq!(x.denominator(), 1 << 55);
    assert_eq!(ToPrimitive::to_f64(&x), Some(0.1));
    assert_eq!(<Rational64 as FromPrimitive>::from_f64(1e300), None);
    // The integer part can fit although neither component does.
    let x: Rational256 = parse(&format!("{}7/{}", u128::MAX, 10));
    assert_eq!(x.to_u128(), Some(u128::MAX));
    let x: Rational256 = parse(&format!("1/{}", u128::MAX));
    assert_eq!((x.to_u64(), x.to_i128()), (Some(0), Some(0)));
    assert_eq!(Rational256::max_value().to_u128(), None);
}

fn bounds<T>(unit: &str)
where
    T: Bounded + CheckedAdd + CheckedSub + CheckedNeg + CheckedMul + One + PartialOrd + Copy,
    T: FromStr<Err = ConversionError> + Display + Debug,
{
    let (lo, hi) = (T::min_value(), T::max_value());
    // Text reduces, so both ends are canonical integers.
    for x in [lo, hi] {
        assert!(!x.to_string().contains('/'));
        assert_eq!(parse::<T>(&x.to_string()), x);
    }
    let step = parse::<T>(unit);
    assert!(step > parse("0") && lo < hi);
    for y in [step, T::one()] {
        assert_eq!(hi.checked_add(&y), None);
        assert_eq!(lo.checked_sub(&y), None);
    }
    assert_eq!(lo.checked_neg(), None);
    assert_eq!(hi.checked_neg().unwrap().checked_sub(&T::one()), Some(lo));
    assert_eq!(hi.checked_mul(&T::one()), Some(hi));
}

#[test]
fn bounded_widths() {
    bounds::<Rational32>("1/4294967295");
    bounds::<Rational64>("1/18446744073709551615");
    bounds::<Rational128>("1/340282366920938463463374607431768211455");
    bounds::<Rational256>(
        "1/115792089237316195423570985008687907853269984665640564039457584007913129639935",
    );
    assert_eq!(Rational32::min_value().into_parts(), (i32::MIN, 1));
    assert_eq!(Rational128::max_value().into_parts(), (i128::MAX, 1));
}

/// A checked method gives None exactly where the operator panics.
fn agree<T: PartialEq + Debug>(checked: Option<T>, operator: impl FnOnce() -> T) {
    assert_eq!(checked, catch_unwind(AssertUnwindSafe(operator)).ok());
}

fn checked<T>()
where
    T: CheckedAdd + CheckedSub + CheckedMul + CheckedDiv + CheckedRem + CheckedNeg,
    T: Neg<Output = T> + FromStr<Err = ConversionError> + Clone + PartialEq + Debug,
{
    let values = [
        "0",
        "1",
        "-1/2",
        "2/3",
        "2147483647",
        "-2147483648",
        "1/4294967295",
        "-2147483648/4294967295",
        "2147483647/4294967294",
    ]
    .map(parse::<T>);
    for x in &values {
        agree(x.checked_neg(), || -x.clone());
        for y in &values {
            agree(CheckedAdd::checked_add(x, y), || x.clone() + y.clone());
            agree(CheckedSub::checked_sub(x, y), || x.clone() - y.clone());
            agree(CheckedMul::checked_mul(x, y), || x.clone() * y.clone());
            agree(CheckedDiv::checked_div(x, y), || x.clone() / y.clone());
            agree(CheckedRem::checked_rem(x, y), || x.clone() % y.clone());
        }
    }
}

#[test]
fn checked_arithmetic() {
    every!(checked);
}

fn powers<T>()
where
    T: Inv<Output = T> + Pow<i32, Output = T> + for<'a> Pow<&'a i32, Output = T>,
    T: FromStr<Err = ConversionError> + PartialEq + Debug,
    for<'a> &'a T: Inv<Output = T> + Pow<i32, Output = T> + Pow<&'a i32, Output = T>,
{
    let n = parse::<T>;
    for (x, k, z) in [
        ("-3/2", 3, "-27/8"),
        ("-3/2", -3, "-8/27"),
        ("5/7", 0, "1"),
        ("0", 0, "1"),
        ("0", 9, "0"),
        ("-1", i32::MIN, "1"),
        ("-1", i32::MAX, "-1"),
    ] {
        assert_eq!(n(x).pow(k), n(z));
        assert_eq!((&n(x)).pow(&k), n(z));
        assert_eq!((&n(x)).pow(k), n(z));
        assert_eq!(n(x).pow(&k), n(z));
    }
    assert_eq!(n("-3/2").inv(), n("-2/3"));
    // A minimum numerator is an even denominator after inversion.
    assert_eq!((&n("-2147483648")).inv(), n("-1/2147483648"));
    assert!(panics(|| n("0").inv()));
    assert!(panics(|| n("0").pow(-1)));
}

fn overflowing_power<T: Pow<i32, Output = T> + FromStr<Err = ConversionError>>() {
    assert!(panics(|| parse::<T>("2").pow(i32::MAX)));
}

#[test]
fn powers_and_inverses() {
    every!(powers);
    overflowing_power::<Rational32>();
    overflowing_power::<Rational64>();
    overflowing_power::<Rational128>();
    overflowing_power::<Rational256>();
    #[cfg(feature = "alloc")]
    {
        // No allocator holds the 2^54 bits of the second power.
        let x = parse::<numkit::Rational>("2").pow(1 << 23);
        assert!(panics(|| x.pow(i32::MAX)));
    }
}

#[test]
fn overflow_panics() {
    // The inverse of a full denominator does not fit a signed numerator.
    let x = Rational32::new(1, u32::MAX).unwrap();
    assert!(panics(|| x.inv()));
    assert!(panics(|| x.pow(-1)));
    assert!(panics(|| x.pow(2)));
    assert!(panics(|| Rational64::min_value().abs()));
    assert!(panics(
        || Rational64::max_value().abs_sub(&Rational64::min_value())
    ));
    assert!(panics(|| Rational128::max_value() + Rational128::one()));
    assert_eq!(
        Rational64::min_value().abs_sub(&Rational64::max_value()),
        Rational64::zero()
    );
    // An even denominator cancels a factor of the minimum numerator.
    assert_eq!(
        Rational32::new(i32::MIN, 6).unwrap().abs().into_parts(),
        (1 << 30, 3)
    );
}

#[test]
fn inherent_methods_win() -> Result<(), ConversionError> {
    let x = Rational64::new(-7, 2)?;
    assert_eq!(x.checked_add(x)?, Rational64::from_integer(-7));
    assert_eq!(x.checked_mul(Rational64::ONE)?, x);
    assert_eq!(x.to_f64().value(), -3.5);
    assert!(Rational64::from_f64(f64::NAN).is_err());
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn unbounded() {
    use numkit::{BigUint, Rational};

    // Heap-backed components with a small integer part.
    let d = (BigUint::from(1u8) << 600usize) + 1u8;
    let x = Rational::from_ratio(-numkit::BigInt::from(d.clone() * 7u8 + 5u8), d).unwrap();
    assert_eq!((x.to_i64(), x.to_u64()), (Some(-7), None));
    assert_eq!(x.abs().to_u8(), Some(7));
    assert_eq!(x.clone().inv().inv(), x);
    assert_eq!(CheckedDiv::checked_div(&x, &Rational::ZERO), None);
    assert_eq!(CheckedDiv::checked_div(&x, &x), Some(Rational::ONE));
    let huge = Rational::from_ratio((numkit::BigInt::from(1) << 700usize) + 1, 1u8.into()).unwrap();
    assert_eq!((huge.to_i128(), huge.to_u128()), (None, None));
    assert_eq!(ToPrimitive::to_f64(&huge), Some(2f64.powi(700)));
    assert_eq!(ToPrimitive::to_f32(&huge), Some(f32::INFINITY));
    // Every finite binary input fits.
    for x in [f64::MAX, f64::from_bits(1), 0.1] {
        let r = <Rational as FromPrimitive>::from_f64(x).unwrap();
        assert_eq!(ToPrimitive::to_f64(&r), Some(x));
    }
    let n = <Rational as FromPrimitive>::from_u128(u128::MAX).unwrap();
    assert_eq!(n.to_u128(), Some(u128::MAX));
}
