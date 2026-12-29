//! Signed axes, poles and directed MPFR references for half-turn functions.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

fn decimal(s: &str) -> Decimal {
    s.parse().unwrap()
}

#[test]
fn directed_mpfr() {
    let mut count = 0;
    for row in include_str!("half_turn.txt").lines() {
        let mut fields = row.split_whitespace();
        let [op, a, b, reference] = [(); 4].map(|_| fields.next().unwrap());
        assert!(fields.next().is_none());
        let x = decimal(a);
        let reference = decimal(reference);
        for p in [1, 7, 34, 100] {
            for mode in [
                Rounding::HalfEven,
                Rounding::HalfUp,
                Rounding::HalfDown,
                Rounding::HalfCeiling,
                Rounding::HalfFloor,
                Rounding::Down,
                Rounding::Up,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                let expected = cx.round(&reference);
                cx.clear_status();
                let got = match op {
                    "tanpi" => cx.tan_pi(&x),
                    "sincpi" => cx.sinc_pi(&x),
                    "asinpi" => cx.asin_pi(&x),
                    "acospi" => cx.acos_pi(&x),
                    "atanpi" => cx.atan_pi(&x),
                    "atan2pi" => cx.atan2_pi(&x, &decimal(b)),
                    _ => panic!("unexpected operation"),
                };
                assert_eq!(got, expected, "{op} {a} {b} p={p} {mode:?}");
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
                count += 1;
            }
        }
    }
    assert_eq!(count, 2640);
}

#[test]
fn poles_and_axes() {
    let mut cx = Context::UNLIMITED;
    for neg in [false, true] {
        let z = Decimal::ZERO.with_sign(neg);
        let a = Decimal::ONE.with_sign(neg);
        let inf = Decimal::INFINITY.with_sign(neg);
        let half = decimal("0.5").with_sign(neg);
        assert_eq!(cx.tan_pi(&half), inf);
        assert_eq!(cx.tan_pi(&decimal("1.50").with_sign(neg)), -&inf);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        for x in [
            &z,
            &decimal("2.00").with_sign(neg),
            &decimal("1e9000").with_sign(neg),
        ] {
            assert_eq!(cx.tan_pi(x).to_string(), z.to_string());
        }
        assert_eq!(cx.tan_pi(&a).to_string(), (-&z).to_string());
        assert_eq!(cx.tan_pi(&decimal("1.25").with_sign(neg)), a);
        assert_eq!(cx.tan_pi(&decimal("0.75").with_sign(neg)), -&a);
        assert_eq!(cx.sinc_pi(&a).to_string(), "0");
        assert_eq!(cx.sinc_pi(&z), Decimal::ONE);
        assert_eq!(cx.asin_pi(&z).to_string(), z.to_string());
        assert_eq!(cx.asin_pi(&a), half);
        assert_eq!(cx.acos_pi(&a), Decimal::from(i32::from(neg)));
        assert_eq!(cx.acos_pi(&z), decimal("0.5"));
        assert_eq!(cx.atan_pi(&z).to_string(), z.to_string());
        assert_eq!(cx.atan_pi(&inf), half);
        assert_eq!(cx.atan_pi(&a), decimal("0.25").with_sign(neg));
        for x in [Decimal::ZERO, Decimal::ONE, Decimal::INFINITY] {
            assert_eq!(cx.atan2_pi(&z, &x).to_string(), z.to_string());
            assert_eq!(cx.atan2_pi(&z, &-&x), a);
        }
        assert_eq!(cx.atan2_pi(&a, &Decimal::ZERO), half);
        assert_eq!(
            cx.atan2_pi(&inf, &Decimal::INFINITY),
            decimal("0.25").with_sign(neg)
        );
        assert_eq!(
            cx.atan2_pi(&inf, &-Decimal::INFINITY),
            decimal("0.75").with_sign(neg)
        );
        assert_eq!(cx.clear_status(), Status::EMPTY);
    }
}

#[test]
fn specials_and_wide_contexts() {
    let mut cx = Context::DEFAULT;
    let s = decimal("-sNaN42");
    let q = decimal("NaN11");
    assert_eq!(cx.atan2_pi(&q, &s).to_string(), "-NaN42");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(cx.sinc_pi(&q).to_string(), "NaN11");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for x in [&Decimal::INFINITY, &-Decimal::INFINITY] {
        assert!(cx.tan_pi(x).is_nan());
        assert!(cx.sinc_pi(x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let outside = decimal("1.000000000000000000001");
    assert!(cx.asin_pi(&outside).is_nan());
    assert!(cx.acos_pi(&-outside).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let x = decimal("0.3");
    let mut exact = Context::UNLIMITED;
    assert!(exact.atan_pi(&x).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    // Twice atan(0.3) is atan(0.6/0.91).
    let mut wide = Context::new(100_001).unwrap();
    let twice = wide.atan2_pi(&decimal("0.6"), &decimal("0.91"));
    let once = wide.atan_pi(&x);
    let sum = wide.mul(&once, &Decimal::from(2));
    let gap = wide.sub(&twice, &sum);
    assert!(gap.is_zero() || gap.adjusted() < -99_999);
}

#[test]
fn extreme_exponents() {
    let mut cx = Context::DEFAULT;
    let tiny = decimal("1e-999999999999999");
    let large = decimal("1e999999999999999");
    let small_angle = decimal("3.183098861837907e-1000000000000000");
    assert_eq!(cx.asin_pi(&tiny), small_angle);
    assert_eq!(cx.atan_pi(&tiny), small_angle);
    assert_eq!(cx.atan2_pi(&Decimal::ONE, &large), small_angle);
    assert_eq!(
        cx.tan_pi(&tiny),
        decimal("3.141592653589793e-999999999999999")
    );
    cx.rounding = Rounding::Floor;
    assert_eq!(cx.sinc_pi(&tiny), decimal("0.9999999999999999"));
    assert_eq!(cx.atan_pi(&large), decimal("0.4999999999999999"));
    assert_eq!(cx.acos_pi(&tiny), decimal("0.4999999999999999"));
    let above = decimal(&format!("1.{}1", "0".repeat(30_000)));
    let below = decimal(&format!("0.{}", "9".repeat(30_001)));
    assert_eq!(cx.sinc_pi(&above), decimal("-1e-30001"));
    assert_eq!(cx.sinc_pi(&below), decimal("1e-30001"));
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.sinc_pi(&above), decimal("-9.999999999999999e-30002"));
    assert_eq!(cx.sinc_pi(&below), decimal("1.000000000000001e-30001"));
    cx.rounding = Rounding::Floor;
    let h = decimal(&format!("0.4{}", "9".repeat(30_000)));
    assert_eq!(cx.tan_pi(&h), decimal("3.183098861837906e30000"));
}

#[test]
fn rounding_range_and_traps() {
    let mut cx = Context::new(1).unwrap();
    assert_eq!(cx.atan_pi(&Decimal::ONE), decimal("0.2"));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    cx.rounding = Rounding::HalfUp;
    assert_eq!(cx.atan_pi(&Decimal::ONE), decimal("0.3"));
    let mut cx = Context::new(7).unwrap().with_exponents(-10, 10).unwrap();
    cx.traps = Status::DIVISION_BY_ZERO;
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.tan_pi(&decimal("-1.5"))),
            Err(Status::DIVISION_BY_ZERO)
        );
    }
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(
        cx.tan_pi(&decimal("0.49999999999999999999")),
        Decimal::INFINITY
    );
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let tiny = cx.atan2_pi(&decimal("-1e-900"), &decimal("1e900"));
    assert!(tiny.is_zero() && tiny.is_sign_negative());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
}

#[test]
fn integer_zeros_obey_clamp() {
    let mut cx = Context::new(4)
        .unwrap()
        .with_exponents(-1, 1)
        .unwrap()
        .with_clamp(true);
    let tangent = cx.tan_pi(&Decimal::ONE);
    assert!(tangent.is_zero() && tangent.is_sign_negative());
    assert_eq!(tangent.exponent(), -2);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let sinc = cx.sinc_pi(&Decimal::ONE);
    assert!(sinc.is_zero() && !sinc.is_sign_negative());
    assert_eq!(sinc.exponent(), -2);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
}
