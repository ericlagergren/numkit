//! Rational logarithms against integer identities and exact dyadic bounds.
#![cfg(feature = "alloc")]

use numkit::{
    BigUint, MAX_EXPONENT, Rounding, Status,
    binary::{Context, Float},
};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfDown,
    Rounding::HalfUp,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::Down,
    Rounding::Up,
    Rounding::ZeroFiveUp,
];

#[test]
fn exact_and_repeating() -> Test {
    let mut c = Context::new(8)?.with_rounding(Rounding::Floor);
    assert_eq!(
        c.log_base(&Float::from(3), &Float::from(9)),
        Float::from(0.5)
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    let mut c = Context::UNLIMITED.with_traps(Status::INVALID_OPERATION);
    for (x, b, z) in [
        (3.0, 9.0, 0.5),
        (27.0, 9.0, 1.5),
        (10.0, 100.0, 0.5),
        (0.75, 0.5625, 0.5),
        (0.5625, 0.75, 2.0),
        (0.125, 4.0, -1.5),
    ] {
        assert_eq!(c.log_base(&Float::from(x), &Float::from(b)), Float::from(z));
    }
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert!(c.log_base(&Float::from(9), &Float::from(27)).is_nan());
    assert_eq!(c.check(), Err(Status::INVALID_OPERATION));
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for (base, neg) in [(0.5, true), (1.5, false)] {
        let zero = c.log_base(&Float::ONE, &Float::from(base));
        assert!(zero.is_zero());
        assert_eq!(zero.is_sign_negative(), neg);
    }
    assert_eq!(c.clear_status(), Status::EMPTY);
    Ok(())
}

#[test]
fn common_roots_against_integer_ratios() -> Test {
    // Form (D·2^s)^m and (D·2^s)^n independently. Bracket m/n on a
    // 96-place binary grid with u128 integer arithmetic, without using
    // binary division or a logarithm. Dyadics, including ties, collapse
    // to one point. Other pairs of endpoints must agree on flags too.
    for (d, s) in [
        (3u8, 0i64),
        (5, 1),
        (15, -4),
        (9, MAX_EXPONENT / 16),
        (3, -MAX_EXPONENT / 16),
    ] {
        let powers = (1..=16u32)
            .map(|i| Float::from_parts(false, BigUint::from(d).pow(i), s * i64::from(i)))
            .collect::<Result<Vec<_>, _>>()?;
        for (i, x) in powers.iter().enumerate() {
            for (j, b) in powers.iter().enumerate() {
                let m = (i as u128 + 1) << 96;
                let n = j as u128 + 1;
                let lo = Float::from_parts(false, (m / n).into(), -96)?;
                let hi = Float::from_parts(false, m.div_ceil(n).into(), -96)?;
                for work in [
                    Context::new(2)?.with_exponents(-1, 1)?,
                    Context::new(8)?,
                    Context::BINARY64,
                ] {
                    for mode in MODES {
                        let mut c = work.with_rounding(mode);
                        let want = c.round(&lo);
                        let flags = c.clear_status();
                        assert_eq!(want, c.round(&hi));
                        assert_eq!(flags, c.clear_status());
                        let got = c.log_base(x, b);
                        assert!(got.total_cmp(&want).is_eq(), "{i} {j} {d} {s} {c:?}");
                        assert_eq!(flags, c.clear_status(), "{i} {j} {d} {s} {c:?}");
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn large_coefficients_and_sparse_exponents() -> Test {
    let mut c = Context::UNLIMITED;
    let d = BigUint::from(3u8);
    let x = Float::from_parts(false, d.pow(65536), 0)?;
    let b = Float::from(3);
    assert_eq!(c.log_base(&x, &b), Float::from(65536));
    assert_eq!(
        c.log_base(&b, &x),
        Float::from_parts(false, BigUint::ONE, -16)?
    );
    let e = MAX_EXPONENT / 2;
    for sign in [-1, 1] {
        let x = Float::from_parts(false, BigUint::ONE, e)?;
        let b = Float::from_parts(false, BigUint::ONE, 2 * e * sign)?;
        assert_eq!(
            c.log_base(&x, &b),
            Float::from(if sign < 0 { -0.5 } else { 0.5 })
        );
    }
    assert_eq!(c.clear_status(), Status::EMPTY);
    // An exact residual ratio alone is insufficient. These cross
    // products exceed i64 and differ by just one in the second case.
    let x = Float::from_parts(false, d.pow(63), 63 * (MAX_EXPONENT / 64))?;
    let b = Float::from_parts(false, d.pow(64), 64 * (MAX_EXPONENT / 64))?;
    assert_eq!(c.log_base(&x, &b), Float::from(63.0 / 64.0));
    assert_eq!(c.clear_status(), Status::EMPTY);
    let u = Float::from_parts(false, d.pow(63), x.exponent() + 1)?;
    let v = Float::from_parts(false, d.pow(64), b.exponent() + 1)?;
    for (x, b) in [
        (u, v),
        (Float::from(15), Float::from(45)),
        (Float::from(3), Float::from(2)),
        (Float::from(9), Float::from(0.75)),
    ] {
        assert!(c.log_base(&x, &b).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
