//! Independent exact-rational containment and radius tightness checks.

use binary_float_lab::{
    Binary, Context, Error, MAX_EXPONENT, Round,
    ball::{Ball, ComplexBox, MAX_MAG_EXPONENT, Mag},
};
use num_bigint::{BigInt, BigUint};
use numkit::Rational;

#[path = "ball/division.rs"]
mod division;
#[path = "ball/roots.rs"]
mod roots;
#[path = "ball/transcendental.rs"]
mod transcendental;

const MODES: [Round; 5] = [
    Round::NearestEven,
    Round::Down,
    Round::Up,
    Round::Zero,
    Round::Away,
];

fn input(n: impl Into<BigInt>, e: i32, radius: Mag) -> Ball {
    let rounded = Context::new(8192, Round::NearestEven)
        .unwrap()
        .from_parts(&n.into(), e)
        .unwrap();
    assert!(rounded.relation.is_eq());
    Ball {
        midpoint: rounded.value,
        radius,
    }
}

fn exact(x: &Binary) -> Rational {
    let (n, d) = x.to_ratio();
    Rational::from_ratio(n, d).unwrap()
}

fn dyadic(n: u64, e: i32) -> Rational {
    Rational::from_ratio(
        BigInt::from(n) << e.max(0) as u32,
        BigUint::from(1u8) << (-e).max(0) as u32,
    )
    .unwrap()
}

fn magnitude(m: Mag) -> Rational {
    dyadic(u64::from(m.significand()), m.exponent())
}

// The immediately preceding representable magnitude is below x.
fn tight(m: Mag, x: Rational) {
    if x == Rational::ZERO {
        assert!(m.is_zero());
        return;
    }
    let n = m.significand();
    assert!((1 << 29..1 << 30).contains(&n));
    let e = m.exponent();
    let previous = if n == 1 << 29 {
        dyadic((1 << 30) - 1, e - 1)
    } else {
        dyadic(u64::from(n - 1), e)
    };
    assert!(previous < x && x <= magnitude(m));
}

#[test]
fn upward_and_tight() {
    assert_eq!(core::mem::size_of::<Mag>(), 8);
    let mut state = 123456789u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let n = state >> (state & 63);
        let e = (state % 601) as i32 - 300;
        let m = Mag::from_parts(n, e).unwrap();
        tight(m, dyadic(n, e));
        m
    };
    for _ in 0..500 {
        let (a, b) = (next(), next());
        tight(a.checked_add(b).unwrap(), magnitude(a) + magnitude(b));
        tight(a.checked_mul(b).unwrap(), magnitude(a) * magnitude(b));
    }
}

#[test]
fn canonical_significands_and_sticky_bits() {
    let cx = Context::new(8192, Round::NearestEven).unwrap();
    for bits in [
        1u32, 29, 30, 31, 32, 33, 63, 64, 65, 95, 96, 97, 128, 129, 4096, 8192,
    ] {
        let top = BigInt::from(1) << (bits - 1);
        for n in [&top + 1, &top - 1, top] {
            let value = cx.from_parts(&n, -17).unwrap().value;
            let m = Mag::from_abs(&value);
            tight(m, exact(&value));
            let negative = cx.from_parts(&-n, -17).unwrap().value;
            assert_eq!(m, Mag::from_abs(&negative));
        }
    }
}

#[test]
fn limits_and_zero() {
    let min = Mag::from_parts(1, -MAX_MAG_EXPONENT).unwrap();
    let max = Mag::from_parts((1 << 30) - 1, MAX_MAG_EXPONENT - 29).unwrap();
    assert_eq!(Mag::from_parts(0, i32::MAX), Ok(Mag::ZERO));
    assert_eq!(Mag::from_parts(1, i32::MIN), Ok(min));
    assert_eq!(Mag::from_parts(1, i32::MAX), Err(Error::Range));
    assert_eq!(min.checked_mul(min), Ok(min));
    assert_eq!(max.checked_add(min), Err(Error::Range));
    assert_eq!(max.checked_mul(max), Err(Error::Range));
    assert_eq!(max.checked_mul(Mag::ZERO), Ok(Mag::ZERO));
    assert_eq!(max.checked_add(Mag::ZERO), Ok(max));
    let cx = Context::new(53, Round::NearestEven).unwrap();
    let point = |e| Ball::point(cx.from_parts(&1.into(), e).unwrap().value);
    for e in [-MAX_EXPONENT, MAX_EXPONENT] {
        assert_eq!(point(e).mul(&point(e), cx), Err(Error::Range));
        assert_eq!(
            point(e).sub(&point(e), cx).unwrap(),
            point(0).sub(&point(0), cx).unwrap()
        );
    }
    let zero = Ball::from_ratio(cx, &0.into(), &1u32.into()).unwrap();
    assert_eq!(point(0).sub(&point(0), cx).unwrap(), zero);
    assert_eq!(point(0).mul(&point(0), cx).unwrap(), point(0));
    assert_eq!(
        Ball::from_ratio(cx, &1.into(), &0u32.into()),
        Err(Error::DivisionByZero)
    );
}

fn endpoints(x: &Ball) -> [Rational; 2] {
    let (c, r) = (exact(&x.midpoint), magnitude(x.radius));
    [&c - &r, c + r]
}

fn contains(x: &Ball, value: Rational) {
    let [lo, hi] = endpoints(x);
    assert!(lo <= value && value <= hi);
}

#[test]
fn real_endpoints_and_complex_corners() {
    for mode in MODES {
        for bits in [1, 2, 7, 29, 30, 31, 53, 128, 256] {
            let cx = Context::new(bits, mode).unwrap();
            let ratio = |n: i32, d: u32| {
                let x = Ball::from_ratio(cx, &n.into(), &d.into()).unwrap();
                contains(&x, Rational::new(n.into(), d.into()).unwrap());
                x
            };
            let a = ratio(-5, 3);
            let b = ratio(7, 11);
            let c = Ball {
                midpoint: ratio(0, 1).midpoint,
                radius: Mag::from_parts(1, -3).unwrap(),
            };
            let d = ratio(-31, 8);
            for (x, y) in [(&a, &b), (&a, &a), (&c, &d), (&c, &c)] {
                for u in endpoints(x) {
                    for v in endpoints(y) {
                        contains(&x.add(y, cx).unwrap(), &u + &v);
                        contains(&x.sub(y, cx).unwrap(), &u - &v);
                        contains(&x.mul(y, cx).unwrap(), &u * &v);
                    }
                }
            }
            let z = ComplexBox { re: a, im: b };
            let w = ComplexBox { re: c, im: d };
            let result = z.mul(&w, cx).unwrap();
            for r in endpoints(&z.re) {
                for s in endpoints(&z.im) {
                    for t in endpoints(&w.re) {
                        for u in endpoints(&w.im) {
                            contains(&result.re, &r * &t - &s * &u);
                            contains(&result.im, &r * &u + &s * &t);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn smallest_midpoint_spacing_and_largest_carry() {
    let cx = Context::new(8192, Round::NearestEven).unwrap();
    let unit = -MAX_EXPONENT - 8192;
    let high = BigInt::from(1) << 8192usize;
    let denominator = BigUint::from(1u8) << (-unit) as u32;
    // The exact ratio is half a spacing above the smallest midpoint.
    let tie = Ball::from_ratio(cx, &(&high + 1), &denominator).unwrap();
    assert_eq!(
        tie.midpoint,
        cx.from_parts(&1.into(), -MAX_EXPONENT).unwrap().value
    );
    assert_eq!(tie.radius, Mag::from_parts(1, unit).unwrap());
    let largest = cx
        .from_parts(&(high - 1), MAX_EXPONENT + 1 - 8192)
        .unwrap()
        .value;
    assert_eq!(
        Mag::from_abs(&largest),
        Mag::from_parts(1, MAX_EXPONENT + 1).unwrap()
    );
}
