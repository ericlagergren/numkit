//! Independent oracle. Choose the grid by comparing exact rationals with
//! powers of two. Round the scaled rational to an integer on that grid.

use core::cmp::Ordering;

use binary_float_lab::{
    Binary, Context, Error, MAX_EXPONENT, MAX_INPUT_BITS, MAX_PRECISION, Round, Rounded,
};
use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};
use numkit::{Rational, Rounding};

const MODES: [(Round, Rounding); 5] = [
    (Round::NearestEven, Rounding::HalfEven),
    (Round::Down, Rounding::Floor),
    (Round::Up, Rounding::Ceiling),
    (Round::Zero, Rounding::Down),
    (Round::Away, Rounding::Up),
];

fn fraction(value: &Binary) -> Rational {
    let (n, d) = value.to_ratio();
    Rational::from_ratio(n, d).unwrap()
}

fn verify(rounded: Rounded, exact: &Rational, bits: u32, mode: Rounding) -> Binary {
    let expected = if exact == &Rational::ZERO {
        Rational::ZERO
    } else {
        let abs = if exact.is_sign_negative() {
            -exact
        } else {
            exact.clone()
        };
        let two = Rational::from_integer(2);
        let mut power = Rational::ONE;
        while power > abs {
            power = power.checked_div(&two).unwrap();
        }
        while &power * &two <= abs {
            power *= &two;
        }
        let unit = power * two.checked_powi(1 - bits as i32).unwrap();
        exact.checked_div(&unit).unwrap().round(mode) * unit
    };
    assert_eq!(
        fraction(&rounded.value),
        expected,
        "{bits} bits {mode:?} on {exact}"
    );
    assert_eq!(rounded.relation, expected.cmp(exact));
    assert!(rounded.value.limbs().len() <= bits.div_ceil(64) as usize);
    if let Some(first) = rounded.value.limbs().next() {
        assert_eq!(first & 1, 1);
    } else {
        assert!(!rounded.value.negative());
        assert_eq!(rounded.value.exponent(), 0);
    }
    rounded.value
}

#[test]
fn against_exact_rationals() {
    let cases: [(i128, u128, i128, u128); 10] = [
        (0, 13, -3, 7),
        (3, 7, 0, 1),
        (1, 10, -7, 13),
        (-1, 3, 1, 3),
        (5, 2, 3, 2),
        (-9991, 8192, -1, 9),
        (17, 5, 22, 7),
        ((1 << 65) + 1, 7, -13, 1 << 60),
        (1, 1 << 90, 5, 1 << 87),
        (i128::MIN, u128::MAX, i128::MAX, u128::MAX),
    ];
    for bits in [1, 2, 7, 32, 53, 63, 64, 65, 127, 128, 129, 257] {
        for (dir, mode) in MODES {
            let ctx = Context::new(bits, dir).unwrap();
            for (n, d, u, v) in cases {
                let convert = |n: i128, d: u128| {
                    let r = ctx.from_ratio(&n.into(), &d.into()).unwrap();
                    verify(r, &Rational::new(n, d).unwrap(), bits, mode)
                };
                let a = convert(n, d);
                let b = convert(u, v);
                let (x, y) = (fraction(&a), fraction(&b));
                verify(ctx.add(&a, &b).unwrap(), &(&x + &y), bits, mode);
                verify(ctx.sub(&a, &b).unwrap(), &(&x - &y), bits, mode);
                verify(ctx.mul(&a, &b).unwrap(), &(&x * &y), bits, mode);
                if y == Rational::ZERO {
                    assert_eq!(ctx.div(&a, &b), Err(Error::DivisionByZero));
                } else {
                    verify(
                        ctx.div(&a, &b).unwrap(),
                        &x.checked_div(&y).unwrap(),
                        bits,
                        mode,
                    );
                }
            }
        }
    }
}

#[test]
fn ties_carries_and_limb_boundaries() {
    for bits in [1u32, 2, 63, 64, 65, 127, 128, 129, 512] {
        let top = BigInt::one() << bits;
        for n in [&top + 1u32, &top + 3u32, (&top << 1u32) - 1u32] {
            for coefficient in [&n, &-&n] {
                let exact = Rational::from_ratio(coefficient.clone(), BigUint::from(2u32)).unwrap();
                for (dir, mode) in MODES {
                    let ctx = Context::new(bits, dir).unwrap();
                    let wide = Context::new(bits + 2, dir)
                        .unwrap()
                        .from_parts(coefficient, -1)
                        .unwrap();
                    assert_eq!(wide.relation, Ordering::Equal);
                    let result = ctx.from_parts(coefficient, -1).unwrap();
                    assert_eq!(ctx.round(&wide.value).unwrap(), result);
                    verify(result, &exact, bits, mode);
                }
            }
        }
    }
    let x = Context::new(65, Round::Down)
        .unwrap()
        .from_parts(&((BigInt::one() << 64u32) + 3u32), 17)
        .unwrap()
        .value;
    assert_eq!(x.limbs().collect::<Vec<_>>(), [3, 1]);
    assert_eq!(x.exponent(), 17);
}

#[test]
fn exact_alignment_and_extreme_exponents() {
    let cx = Context::new(MAX_PRECISION, Round::NearestEven).unwrap();
    let one = BigInt::one();
    let high = cx.from_parts(&one, MAX_EXPONENT).unwrap().value;
    let low = cx.from_parts(&one, -MAX_EXPONENT).unwrap().value;
    assert_eq!(
        cx.mul(&low, &high).unwrap().value.to_ratio(),
        (one.clone(), BigUint::one())
    );
    assert_eq!(cx.mul(&low, &low), Err(Error::Range));
    assert_eq!(cx.div(&high, &low), Err(Error::Range));
    assert_eq!(
        cx.add(&high, &low).unwrap(),
        Rounded {
            value: high.clone(),
            relation: Ordering::Less
        }
    );
    let tiny = cx.sub(&high, &high).unwrap();
    assert_eq!(tiny.value.to_ratio(), (BigInt::zero(), BigUint::one()));
    let big = (&one << (MAX_PRECISION - 1)) + 1u32;
    let a = cx.from_parts(&big, 0).unwrap().value;
    let b = cx.from_parts(&one, MAX_PRECISION as i32 - 1).unwrap().value;
    let small = Context::new(1, Round::Down).unwrap().sub(&a, &b).unwrap();
    assert_eq!(small.value.to_ratio(), (one, BigUint::one()));
    assert_eq!(small.relation, Ordering::Equal);
}

#[test]
fn limits_and_exponent_carry() {
    for bits in [0, MAX_PRECISION + 1, u32::MAX] {
        assert!(matches!(
            Context::new(bits, Round::Up),
            Err(Error::Precision)
        ));
    }
    let up = Context::new(3, Round::Up).unwrap();
    let down = Context::new(3, Round::Down).unwrap();
    for e in [i32::MIN, i32::MAX] {
        assert_eq!(up.from_parts(&1.into(), e), Err(Error::Range));
    }
    assert_eq!(
        up.from_parts(&15.into(), MAX_EXPONENT - 3),
        Err(Error::Range)
    );
    assert!(down.from_parts(&15.into(), MAX_EXPONENT - 3).is_ok());
    assert!(up.from_parts(&15.into(), -MAX_EXPONENT - 4).is_ok());
    assert_eq!(
        down.from_parts(&15.into(), -MAX_EXPONENT - 4),
        Err(Error::Range)
    );
    assert_eq!(
        up.from_ratio(&BigInt::zero(), &BigUint::zero()),
        Err(Error::DivisionByZero)
    );
    let large = BigUint::one() << MAX_INPUT_BITS;
    assert_eq!(up.from_ratio(&1.into(), &large), Err(Error::Range));
    assert_eq!(up.from_parts(&BigInt::from(large), 0), Err(Error::Range));
    let max = BigUint::one() << (MAX_INPUT_BITS - 1);
    assert_eq!(
        up.from_ratio(&BigInt::from(max.clone()), &max)
            .unwrap()
            .relation,
        Ordering::Equal
    );
}

/// A 24-bit downward subtraction with a long alignment. Check the
/// neighboring values explicitly at spacing 2^-20 near eight.
#[test]
fn opposite_sign_grid_step() {
    let ctx = Context::new(24, Round::Down).unwrap();
    let a = ctx
        .from_ratio(&65537.into(), &8191u32.into())
        .unwrap()
        .value;
    let b = ctx
        .from_ratio(&17.into(), &4294967291u32.into())
        .unwrap()
        .value;
    assert_eq!(fraction(&a), Rational::new(65545, 1 << 13).unwrap());
    assert_eq!(fraction(&b), Rational::new(17, 1 << 32).unwrap());
    let result = ctx.sub(&a, &b).unwrap();
    assert_eq!(result.relation, Ordering::Less);
    assert_eq!(
        fraction(&result.value),
        Rational::new(8389759, 1 << 20).unwrap()
    );
    let exact = fraction(&a) - fraction(&b);
    assert!(fraction(&result.value) < exact && exact < fraction(&a));
}
