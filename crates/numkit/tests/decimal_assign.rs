//! Assignment must preserve the borrowed operators' precision and quantum.
#![allow(clippy::unwrap_used, reason = "generated inputs are decimal literals")]

use core::cmp::Ordering;

use numkit::Decimal;

fn compare(x: &Decimal, y: &Decimal) {
    macro_rules! check {
        ($assign:tt, $op:tt) => {{
            let expected = x $op y;
            #[cfg(has_allocator_api)]
            {
                let arena = std::alloc::System;
                let mut left = x.clone_in(&arena);
                left $assign y;
                assert!(left.total_cmp(&expected).is_eq());
                let mut global = x.clone();
                global $assign &y.clone_in(&arena);
                assert!(global.total_cmp(&expected).is_eq());
            }
            let mut z = x.clone();
            z $assign y;
            assert_eq!(z.total_cmp(&expected), Ordering::Equal, "{} {} {} = {} vs {}", x, stringify!($op), y, z, expected);
            let mut z = x.clone();
            z $assign y.clone();
            assert_eq!(z.total_cmp(&expected), Ordering::Equal);
        }};
    }
    check!(+=, +);
    check!(-=, -);
    check!(*=, *);
    check!(/=, /);
    check!(%=, %);
}

#[test]
fn signs_scales_and_special_values() {
    for x in [
        "5",
        "-0.00",
        "Infinity",
        "-sNaN23",
        "NaN17",
        &"7".repeat(76),
        &format!("-{}E-3", "9".repeat(95)),
    ] {
        let a: Decimal = x.parse().unwrap();
        for y in [
            "0",
            "-0.0",
            "1",
            "-1",
            "2",
            "3",
            "10",
            "1E+40",
            "1E-513",
            "NaN2",
            "-Infinity",
            "sNaN1",
            &"7".repeat(76),
            &"9".repeat(95),
        ] {
            compare(&a, &y.parse().unwrap());
        }
    }
}

#[test]
fn word_boundaries_and_reversed_borrows() {
    let mut state = 14363u64;
    let mut operand = |width: usize, gap: i32| {
        let mut s = String::from(if state & 1 == 0 { "7" } else { "-4" });
        for _ in 1..width {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            s.push(char::from(b'0' + (state % 10) as u8));
        }
        format!("{s}E{gap}").parse::<Decimal>().unwrap()
    };
    for n in [39, 40, 56, 57, 58, 100, 190, 800] {
        for m in [1, 17, 19, 20, 34, 38, 39, 57, 123, n, n + 1] {
            for gap in [-38, -20, -19, -18, -1, 0, 1, 5, 18, 19, 20, 38] {
                compare(&operand(n, gap), &operand(m, 0));
            }
        }
    }
}

#[test]
fn remainder_assignment_observes_exponent_limits() {
    use numkit::{BigUint, MAX_EXPONENT, MAX_PRECISION};

    for exp in [MAX_EXPONENT, -MAX_EXPONENT - MAX_PRECISION as i64] {
        let x = Decimal::from_parts(false, BigUint::from(10u8).pow(39), exp).unwrap();
        let y = Decimal::from_parts(false, BigUint::from(10u8).pow(40), exp).unwrap();
        let expected = &x % &y;
        let mut result = x;
        result %= &y;
        assert_eq!(result.total_cmp(&expected), Ordering::Equal, "{exp}");
    }
}

#[test]
fn inline_product_carries_and_promotion() {
    const BASE: u128 = 10_000_000_000_000_000_000;
    let values = [
        0,
        1,
        2,
        BASE - 1,
        BASE,
        BASE + 1,
        u128::MAX / BASE,
        u128::MAX / BASE + 1,
        10u128.pow(34) - 1,
        BASE * BASE - 1,
        BASE * BASE,
        u128::MAX,
    ];
    for a in values {
        for b in values {
            let x = -Decimal::from(a);
            let y = Decimal::from(b);
            let expected = &x * &y;
            let mut z = x;
            z *= &y;
            assert_eq!(z.total_cmp(&expected), Ordering::Equal, "{a} * {b}");
            assert_eq!(z.mantissa(), a.checked_mul(b));
        }
    }
}

#[test]
fn inline_product_exponent_limits() {
    use numkit::{BigUint, MAX_EXPONENT};

    for exp in [
        MAX_EXPONENT - 75,
        MAX_EXPONENT - 74,
        MAX_EXPONENT,
        -MAX_EXPONENT,
    ] {
        let mut x = Decimal::from_parts(true, BigUint::from(10u8).pow(37), exp).unwrap();
        let y = Decimal::new(10i128.pow(38) - 1, 0);
        let expected = &x * &y;
        x *= y;
        assert_eq!(x.total_cmp(&expected), Ordering::Equal, "{exp}");
    }
}

#[test]
fn inline_quotient_guards_and_exact_zeros() {
    // Equal widths give 16 significant digits on either side of one.
    // Exercise ties of both parities, sticky tails and a rounding carry.
    let d = 10u128.pow(33);
    for a in [
        d,
        5 * d,
        d / 2,
        d + 5 * 10u128.pow(17) - 1,
        d + 5 * 10u128.pow(17),
        d + 5 * 10u128.pow(17) + 1,
        d + 15 * 10u128.pow(17),
        10 * d - 1,
        d - 1,
    ] {
        for b in [d, 3 * d, d - 1] {
            compare(&Decimal::new(-(a as i128), 4), &Decimal::new(b as i128, 2));
        }
    }
}

#[test]
fn inline_quotient_normalization_and_scale_limits() {
    use numkit::{BigUint, MAX_EXPONENT};
    for d in [
        u64::MAX as u128,
        1 << 64,
        (1 << 64) + 1,
        10u128.pow(33),
        (1 << 127) - 1,
        1 << 127,
        u128::MAX,
    ] {
        let y = Decimal::from(d);
        for n in [1, 16, 17, 18, 19, 20, 30, 31, 32, 33, 34, 37, 38] {
            let a = BigUint::from(10u8).pow(n) - 1u8;
            for exp in [0, MAX_EXPONENT, -MAX_EXPONENT, -MAX_EXPONENT - 16] {
                let mut x = Decimal::from_parts(true, a.clone(), exp).unwrap();
                let expected = &x / &y;
                x /= &y;
                assert_eq!(x.total_cmp(&expected), Ordering::Equal, "{a}E{exp} / {d}");
            }
        }
    }
}

#[test]
fn promoted_addition_preserves_context_limits() {
    let n = "9".repeat(76);
    let larger = "6".repeat(96);
    for e in [0, numkit::MAX_EXPONENT - 75, -numkit::MAX_EXPONENT - 100] {
        let x: Decimal = format!("{n}e{e}").parse().unwrap();
        for m in ["1", &n, &larger] {
            let y: Decimal = format!("{m}e{e}").parse().unwrap();
            for negative in [false, true] {
                let mut acc = x.clone().with_sign(negative);
                let rhs = y.clone().with_sign(negative);
                let expected = &acc + &rhs;
                acc += &rhs;
                assert!(acc.total_cmp(&expected).is_eq());
            }
        }
    }
}

#[cfg(feature = "apd")]
#[test]
fn signed_unary_rounding() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Context, Rounding};
    for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
        for text in [
            "0.00",
            "-0.00",
            "-99999999999999999999999999999999999999991",
            "sNaN47",
        ] {
            let x = text.parse::<Decimal>()?;
            let mut a = Context::new(8)?.with_rounding(mode);
            let mut b = a;
            let expected = if x.is_nan() {
                b.round(&x)
            } else {
                b.plus(&-&x)
            };
            assert!(a.minus(&x).total_cmp(&expected).is_eq());
            assert_eq!(a.status(), b.status());
            let expected = if x.is_nan() {
                b.round(&x)
            } else {
                b.round(&x.abs())
            };
            assert!(a.abs(&x).total_cmp(&expected).is_eq());
            assert_eq!(a.status(), b.status());
        }
    }
    Ok(())
}

/// Reach the same coefficient by growing, shrinking and parsing. Numeric
/// results and the availability of a native mantissa must agree throughout.
#[test]
fn repeated_coefficient_boundary_crossings() {
    use numkit::{BigUint, Context};

    let max = BigUint::from(u128::MAX);
    let fourth = BigUint::from(10u8).pow(57);
    for boundary in [&max + 1u8, fourth] {
        let below = &boundary - 1u8;
        let initial = Decimal::from(below.clone());
        let expected: Decimal = boundary.to_string().parse().unwrap();
        let mut x = initial.clone();
        for _ in 0..32 {
            x += &Decimal::ONE;
            assert_eq!(x.mantissa(), None);
            assert_eq!(x.coefficient(), boundary);
            assert_eq!(x.total_cmp(&expected), Ordering::Equal);
            assert_eq!(
                x.clone().into_coefficient(),
                expected.clone().into_coefficient()
            );
            assert!(x > initial);
            x -= &Decimal::ONE;
            assert_eq!(x.coefficient(), below);
            assert_eq!(x.mantissa(), u128::try_from(&below).ok());
            assert_eq!(x.total_cmp(&initial), Ordering::Equal);
        }
    }

    let mut ctx = Context::new(60).unwrap();
    let two = Decimal::from(2);
    let mut x = Decimal::from(u128::MAX);
    for _ in 0..32 {
        let product = ctx.mul(&x, &two);
        assert_eq!(product.coefficient(), &max * 2u8);
        x = ctx.div(&product, &two);
        assert_eq!(x.mantissa(), Some(u128::MAX));
        assert_eq!(x.exponent(), 0);
    }
    assert!(ctx.status().is_empty());
}

/// Check the value itself before cloning. A clone could discard retained storage.
#[test]
fn native_arithmetic_after_cancellation() {
    use std::hash::{DefaultHasher, Hash, Hasher};

    use numkit::{Context, Total};

    fn hash(x: Decimal) -> u64 {
        let mut h = DefaultHasher::new();
        Total::new(x).hash(&mut h);
        h.finish()
    }

    let floor = 10u128.pow(38);
    for n in [
        floor - 1,
        floor,
        floor + 1,
        u128::MAX / 2,
        u128::MAX - 2,
        u128::MAX,
    ] {
        let expected = Decimal::from(n);
        let mut x = Decimal::from(u128::MAX);
        x += &Decimal::ONE;
        x -= &Decimal::from(u128::MAX - n + 1);
        assert_eq!(x.mantissa(), Some(n));
        assert_eq!(u128::try_from(&x), Ok(n));
        assert_eq!(x.total_cmp(&expected), Ordering::Equal);
        assert_eq!(expected.total_cmp(&x), Ordering::Equal);
        assert_eq!(x.to_string(), n.to_string());
        assert_eq!(
            x.coefficient_limbs().as_slice(),
            expected.coefficient_limbs().as_slice()
        );
        assert!(x > Decimal::from(n - 1));
        if n < u128::MAX {
            assert!(x < Decimal::from(n + 1));
        }
        let mut a = Context::new(39).unwrap();
        let mut b = a;
        let two = Decimal::from(2);
        assert_eq!(a.mul(&x, &two), b.mul(&expected, &two));
        assert_eq!(a.status(), b.status());
        assert_eq!(a.div(&x, &two), b.div(&expected, &two));
        assert_eq!(a.status(), b.status());
        x -= &Decimal::ONE;
        x += &Decimal::ONE;
        assert_eq!(x.mantissa(), Some(n));
        assert_eq!(hash(x), hash(expected));
    }
}
