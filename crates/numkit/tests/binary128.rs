//! Raw IEEE binary128 interchange, independent reference values and grid boundaries.
#![cfg(all(feature = "apd", feature = "apr"))]
use core::cmp::Ordering;

use numkit::{BigInt, BigUint, Conversion, ConversionError, Decimal as D, Rational as Q, Rounding};

type Test = Result<(), Box<dyn std::error::Error>>;
const SIGN: u128 = 1 << 127;
const INF: u128 = 0x7fff << 112;
const NORMAL: u128 = 1 << 112;
const ONE: u128 = 0x3fff << 112;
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

fn compare(bits: u128, q: &Q) -> Result<Ordering, ConversionError> {
    match bits & !SIGN {
        INF => Ok(if bits & SIGN == 0 {
            Ordering::Greater
        } else {
            Ordering::Less
        }),
        _ => Ok(Q::from_binary128_bits(bits)?.cmp(q)),
    }
}

#[test]
fn glibc_and_quadmath() -> Test {
    let mut count = 0;
    for row in include_str!("binary128.txt").lines().skip(1) {
        let mut fields = row.split_whitespace();
        let x: D = fields.next().ok_or("input")?.parse()?;
        let q = x.to_rational()?;
        for mode in [
            Rounding::HalfEven,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::Down,
        ] {
            let expected = u128::from_str_radix(fields.next().ok_or("bits")?, 16)?;
            let order = compare(expected, &q)?;
            assert_eq!(
                x.to_binary128_bits_round(mode),
                (expected, Some(order)),
                "{row} {mode:?}"
            );
            assert_eq!(
                q.to_binary128_bits_round(mode),
                (expected, order),
                "{row} {mode:?}"
            );
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 136);
    Ok(())
}

#[test]
fn all_modes_at_ties() -> Test {
    let two = Q::from_integer(2);
    for lower in [
        0,
        1,
        NORMAL - 1,
        NORMAL,
        ONE - 1,
        ONE,
        ONE + 1,
        INF - 2,
        INF - 1,
    ] {
        let a = Q::from_binary128_bits(lower)?;
        let b = if lower + 1 == INF {
            Q::from_ratio(BigInt::from(1) << 16384usize, BigUint::from(1u8))?
        } else {
            Q::from_binary128_bits(lower + 1)?
        };
        let mid = (&a + &b) / &two;
        let decimal = mid.to_decimal_exact()?;
        for neg in [false, true] {
            let sign = if neg { SIGN } else { 0 };
            let q = if neg { -&mid } else { mid.clone() };
            let x = decimal.clone().with_sign(neg);
            let odd = lower & 1 != 0;
            let up = [odd, true, false, !neg, neg, false, true, !neg, neg, !odd];
            for (mode, increase) in MODES.into_iter().zip(up) {
                let expected = sign | (lower + u128::from(increase));
                let order = if increase == neg {
                    Ordering::Less
                } else {
                    Ordering::Greater
                };
                assert_eq!(
                    x.to_binary128_bits_round(mode),
                    (expected, Some(order)),
                    "{lower:x} {neg} {mode:?}"
                );
                assert_eq!(
                    q.to_binary128_bits_round(mode),
                    (expected, order),
                    "{lower:x} {neg} {mode:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn long_tail_and_extreme_decimal_exponents() -> Test {
    let half =
        Q::from_ratio(BigInt::from(1), BigUint::from(1u8) << 16495usize)?.to_decimal_exact()?;
    let tiny = D::new(1, 20000);
    let below = &half - &tiny;
    let above = &half + &tiny;
    assert_eq!(below.to_binary128_bits(), Conversion::Inexact(0));
    assert_eq!(half.to_binary128_bits(), Conversion::Inexact(0));
    assert_eq!(above.to_binary128_bits(), Conversion::Inexact(1));
    assert_eq!(
        (D::ONE + tiny).to_binary128_bits_round(Rounding::Ceiling),
        (ONE + 1, Some(Ordering::Greater))
    );
    let small: D = "-1e-999999999999999999".parse()?;
    let large: D = "1e999999999999999999".parse()?;
    assert_eq!(
        small.to_binary128_bits_round(Rounding::Floor),
        (SIGN | 1, Some(Ordering::Less))
    );
    assert_eq!(
        large.to_binary128_bits_round(Rounding::Down),
        (INF - 1, Some(Ordering::Less))
    );
    assert_eq!(large.to_binary128_bits(), Conversion::Inexact(INF));
    Ok(())
}

#[test]
fn finite_round_trips() -> Test {
    for field in [
        0, 1, 2, 15, 1023, 16000, 16382, 16383, 16384, 16500, 32765, 32766,
    ] {
        for tail in [
            0,
            1,
            2,
            0x1234567890abcdef0123456789ab,
            NORMAL / 2,
            NORMAL - 2,
            NORMAL - 1,
        ] {
            for sign in [0, SIGN] {
                let bits = sign | ((field as u128) << 112) | tail;
                let d = D::from_binary128_bits(bits);
                assert!(d.is_exact());
                let x = d.into_value();
                assert_eq!(x.to_binary128_bits(), Conversion::Exact(bits));
                let q = Q::from_binary128_bits(bits)?;
                assert_eq!(x.to_rational()?, q);
                assert_eq!(
                    q.to_binary128_bits(),
                    Conversion::Exact(if bits == SIGN { 0 } else { bits })
                );
            }
        }
    }
    assert_eq!(D::from_binary128_bits(ONE).into_value().to_string(), "1");
    Ok(())
}

#[test]
fn specials_and_zero_signs() {
    for sign in [0, SIGN] {
        let z = D::from_binary128_bits(sign).into_value();
        assert_eq!(z.to_binary128_bits(), Conversion::Exact(sign));
        let inf = D::from_binary128_bits(sign | INF);
        assert!(inf.is_exact());
        assert_eq!(
            inf.into_value().to_binary128_bits(),
            Conversion::Exact(sign | INF)
        );
        assert_eq!(
            Q::from_binary128_bits(sign | INF),
            Err(ConversionError::NonFinite)
        );
        for payload in [1, (NORMAL / 2) | 7, NORMAL - 1] {
            let bits = sign | INF | payload;
            let nan = D::from_binary128_bits(bits);
            assert!(!nan.is_exact());
            let n = nan.into_value();
            assert!(n.is_nan());
            assert_eq!(
                n.to_binary128_bits_round(Rounding::HalfEven),
                (sign | INF | (NORMAL / 2), None)
            );
            assert!(!n.to_binary128_bits().is_exact());
            assert_eq!(
                Q::from_binary128_bits(bits),
                Err(ConversionError::NonFinite)
            );
        }
    }
}
