//! Public binary conversions with independent MPFR and Dashu references.
#![cfg(feature = "compare")]
#![forbid(unsafe_code)]

use std::cmp::Ordering::{self, Equal, Greater, Less};

use dashu_float::{
    Context as DashContext, FBig,
    round::{Round as DashRound, mode},
};
use num_bigint::{BigInt, BigUint, Sign};
use numkit::{
    Decimal, Rational, Rounding, Status,
    binary::{Context, Float},
};
use rug::{Float as MpFloat, Integer, float::Round};

/// Load the complete integer before requesting the target precision.
fn integer(text: &str) -> MpFloat {
    let n: Integer = text.parse().unwrap();
    MpFloat::with_val(n.significant_bits().max(2), n)
}

/// Compare exact dyadics by cross multiplication. The three libraries
/// can place different numbers of trailing zeros in their significands.
fn check_dyadic((n, d): &(BigInt, BigUint), significand: String, exponent: i32) {
    let s: BigInt = significand.parse().unwrap();
    assert_eq!(
        n << (-exponent).max(0),
        (s * BigInt::from(d.clone())) << exponent.max(0)
    );
}

fn compare<R: DashRound>(bits: u32, rounding: Rounding, mp_round: Round) {
    let mut cx = Context::new(bits as usize).unwrap();
    cx.rounding = rounding;
    let dash = DashContext::<R>::new(bits as usize);
    let mut check = |n: BigInt, d: BigUint, decimal: Option<Decimal>| {
        let (numerator, denominator) = (n.to_string(), d.to_string());
        let (mp, direction) = MpFloat::with_val_round(
            bits,
            &integer(&numerator) / &integer(&denominator),
            mp_round,
        );
        let a = FBig::<R>::from_parts(numerator.parse().unwrap(), 0);
        let b = FBig::<R>::from_parts(denominator.parse().unwrap(), 0);
        let reference = dash.div(a.repr(), b.repr()).unwrap().value();

        let flags = if direction == Equal {
            Status::EMPTY
        } else {
            Status::INEXACT | Status::ROUNDED
        };
        let x = cx.from_ratio(n.clone(), d.clone());
        assert_eq!(
            cx.clear_status(),
            flags,
            "{n}/{d} at {bits} bits, {rounding:?}"
        );
        let ratio = x.to_ratio().unwrap();
        let (m, e) = mp.to_integer_exp().unwrap();
        check_dyadic(&ratio, m.to_string(), e);
        check_dyadic(
            &ratio,
            reference.repr().significand().to_string(),
            reference.repr().exponent().try_into().unwrap(),
        );
        assert_eq!(
            (&ratio.0 * BigInt::from(d.clone())).cmp(&(&n * BigInt::from(ratio.1.clone()))),
            direction
        );

        let r = Rational::from_ratio(n, d).unwrap();
        assert_eq!(cx.from_rational(&r), x);
        assert_eq!(cx.clear_status(), flags);
        if let Some(decimal) = decimal {
            assert_eq!(cx.from_decimal(&decimal), x);
            assert_eq!(cx.clear_status(), flags);
        }
        let rational = x.to_rational().unwrap();
        assert_eq!((rational.numerator(), rational.denominator()), ratio);
        assert_eq!(x.to_decimal_exact().unwrap().to_ratio().unwrap(), ratio);
    };

    for (negative, sign) in [(false, Sign::Plus), (true, Sign::Minus)] {
        let signed = |m: BigUint| BigInt::from_biguint(sign, m);
        check(signed(1u8.into()), 3u8.into(), None);
        check(
            signed(1u8.into()),
            10u8.into(),
            Some(Decimal::from_parts(negative, 1u8.into(), -1).unwrap()),
        );
        // On the grid k/2^(bits+5), consecutive floats in [1, 2)
        // differ by 64 grid steps. Test either side of an even and
        // odd tie, and the midpoint carrying into the next binade.
        let scale = bits + 5;
        let d = BigUint::ONE << scale;
        let fives = BigUint::from(5u8).pow(scale);
        let mut dyadic = |m: BigUint| {
            let decimal = Decimal::from_parts(negative, &m * &fives, -i64::from(scale)).unwrap();
            check(signed(m), d.clone(), Some(decimal));
        };
        dyadic(d.clone());
        for middle in [&d + 32u8, &d + 96u8, (&d << 1usize) - 32u8] {
            for m in [&middle - 1u8, middle.clone(), &middle + 1u8] {
                dyadic(m);
            }
        }
    }
}

#[test]
fn public_conversions_match_both_references() {
    for bits in [3, 24, 53, 113, 257] {
        compare::<mode::HalfEven>(bits, Rounding::HalfEven, Round::Nearest);
        compare::<mode::Down>(bits, Rounding::Floor, Round::Down);
        compare::<mode::Up>(bits, Rounding::Ceiling, Round::Up);
        compare::<mode::Zero>(bits, Rounding::Down, Round::Zero);
        compare::<mode::Away>(bits, Rounding::Up, Round::AwayZero);
    }
}

/// Keep the exact source wider than either destination. The low bit
/// around a binary32 tie disappears if the conversion goes through f64.
#[test]
fn ieee_words_and_direction() {
    for (p, emin, emax) in [(24, -126, 127), (53, -1022, 1023)] {
        let unit = emin - (p - 1);
        let leading = 1_u128 << p;
        for negative in [false, true] {
            let check = |m: u128, e: i32, direction: Ordering| {
                let x = Float::from_parts(negative, m.into(), e.into()).unwrap();
                let reference = MpFloat::with_val(128, m) << e;
                let reference = if negative { -reference } else { reference };
                let (rounded, decoded) = if p == 24 {
                    let y = x.to_f32();
                    assert_eq!(y.is_exact(), direction == Equal);
                    assert_eq!(y.value().to_bits(), reference.to_f32().to_bits());
                    (MpFloat::with_val(128, y.value()), Float::from(y.value()))
                } else {
                    let y = x.to_f64();
                    assert_eq!(y.is_exact(), direction == Equal);
                    assert_eq!(y.value().to_bits(), reference.to_f64().to_bits());
                    (MpFloat::with_val(128, y.value()), Float::from(y.value()))
                };
                let expected = if negative {
                    direction.reverse()
                } else {
                    direction
                };
                assert_eq!(rounded.partial_cmp(&reference), Some(expected));
                assert_eq!(decoded.is_sign_negative(), negative);
                assert_eq!(decoded.partial_cmp(&x), Some(expected));
                if !rounded.is_zero() && rounded.is_finite() {
                    let (m, e) = rounded.to_integer_exp().unwrap();
                    check_dyadic(&decoded.to_ratio().unwrap(), m.to_string(), e);
                } else {
                    assert_eq!(decoded.is_zero(), rounded.is_zero());
                    assert_eq!(decoded.is_infinite(), rounded.is_infinite());
                }
            };
            check(0, 0, Equal);
            check(1, unit, Equal);
            check(leading - 1, emax - p + 1, Equal);
            for (twice, e) in [
                (1, unit - 1),           // zero to smallest subnormal
                (leading - 1, unit - 1), // largest subnormal to smallest normal
                (leading + 1, -p),
                (leading + 3, -p),
                (2 * leading - 1, emax - p), // overflow threshold
            ] {
                let midpoint = twice << 60;
                check(midpoint - 1, e - 60, Less);
                // At a tie, the second-lowest bit is the low
                // endpoint's parity. Round up when that bit is set.
                check(
                    midpoint,
                    e - 60,
                    if twice & 2 == 0 { Less } else { Greater },
                );
                check(midpoint + 1, e - 60, Greater);
            }
        }
    }
}
