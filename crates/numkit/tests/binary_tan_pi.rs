//! Binary half-turn tangent against independent Arb enclosures.
#![cfg(feature = "alloc")]

use numkit::{
    BigUint, MAX_EXPONENT, MAX_PRECISION, Rounding, Status,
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
fn independent_arb_intervals() -> Test {
    let mut rows = 0;
    for line in include_str!("binary_tan_pi.txt").lines() {
        let [x, lo, hi]: [Float; 3] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid tangent row")?;
        for work in [
            Context::new(3)?.with_exponents(-3, 3)?,
            Context::BINARY32,
            Context::BINARY64,
            Context::BINARY128,
            Context::new(256)?,
        ] {
            for mode in MODES {
                let mut c = work.with_rounding(mode);
                let expected = c.round(&lo);
                let status = c.clear_status();
                assert_eq!(expected, c.round(&hi));
                assert_eq!(status, c.clear_status());
                assert!(status.contains(Status::INEXACT | Status::ROUNDED));
                let actual = c.tan_pi(&x);
                assert_eq!(actual, expected, "x={x} {c:?}");
                assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
                assert_eq!(c.status(), status, "x={x} {c:?}");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 30);
    Ok(())
}

#[test]
fn exact_quarters_zeros_and_poles() -> Test {
    let mut c = Context::UNLIMITED.with_traps(Status::DIVISION_BY_ZERO);
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let odd = Float::from_parts(false, (BigUint::ONE << 4096usize) + 1u8, 0)?;
    for x in [Float::ZERO, Float::from(2), huge] {
        for value in [x.clone(), -x] {
            let y = c.tan_pi(&value);
            assert!(y.is_zero());
            assert_eq!(y.is_sign_negative(), value.is_sign_negative());
        }
    }
    for x in [Float::ONE, Float::from(3), odd.clone()] {
        assert!(c.tan_pi(&x).is_zero() && c.tan_pi(&x).is_sign_negative());
        assert!(!c.tan_pi(&-x).is_sign_negative());
    }
    for x in [
        Float::from(0.25),
        Float::from(1.25),
        &odd + Float::from(0.25),
    ] {
        assert_eq!(c.tan_pi(&x), Float::ONE);
        assert_eq!(c.tan_pi(&-x), -Float::ONE);
    }
    assert_eq!(Float::from(0.75).tan_pi(), -Float::ONE);
    assert_eq!(c.clear_status(), Status::EMPTY);
    for (x, sign) in [
        (Float::from(0.5), false),
        (Float::from(1.5), true),
        (odd + Float::from(0.5), true),
    ] {
        for (value, neg) in [(x.clone(), sign), (-x, !sign)] {
            let y = c.tan_pi(&value);
            assert!(y.is_infinite());
            assert_eq!(y.is_sign_negative(), neg);
            assert_eq!(c.check(), Err(Status::DIVISION_BY_ZERO));
            assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        }
    }
    Ok(())
}

#[test]
fn exceptional_inputs_and_exhaustion() -> Test {
    let mut c = Context::UNLIMITED;
    assert!(c.tan_pi(&Float::NAN).is_nan());
    assert_eq!(c.clear_status(), Status::EMPTY);
    for x in [Float::SNAN, Float::INFINITY, -Float::INFINITY] {
        assert!(c.tan_pi(&x).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for mut exhausted in [c, Context::new(MAX_PRECISION)?] {
        assert!(exhausted.tan_pi(&Float::from(0.125)).is_nan());
        assert_eq!(exhausted.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
