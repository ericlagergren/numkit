//! Binary normalized sinc against independent Arb enclosures.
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
    for line in include_str!("binary_sinc.txt").lines() {
        let [x, lo, hi]: [Float; 3] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid sinc row")?;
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
                let actual = c.sinc_pi(&x);
                assert_eq!(actual, expected, "x={x} {c:?}");
                assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
                assert_eq!(c.status(), status, "x={x} {c:?}");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 32);
    Ok(())
}

#[test]
fn exact_and_special() -> Test {
    let mut c = Context::UNLIMITED;
    for z in [Float::ZERO, -Float::ZERO] {
        assert_eq!(c.sinc_pi(&z), Float::ONE);
    }
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    for k in [Float::ONE, -Float::ONE, huge] {
        let y = c.sinc_pi(&k);
        assert!(y.is_zero() && !y.is_sign_negative());
    }
    assert!(c.sinc_pi(&Float::NAN).is_nan());
    assert_eq!(c.clear_status(), Status::EMPTY);
    for bad in [Float::SNAN, Float::INFINITY, -Float::INFINITY] {
        assert!(c.sinc_pi(&bad).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for mut exhausted in [c, Context::new(MAX_PRECISION)?] {
        assert!(exhausted.sinc_pi(&Float::from(0.5)).is_nan());
        assert_eq!(exhausted.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn sparse_arguments_and_parity() -> Test {
    let x = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT)?;
    for mode in MODES {
        let mut c = Context::BINARY64
            .with_rounding(mode)
            .with_traps(Status::INEXACT);
        let expected = if matches!(
            mode,
            Rounding::Floor | Rounding::Down | Rounding::ZeroFiveUp
        ) {
            c.next_minus(&Float::ONE)
        } else {
            Float::ONE
        };
        assert_eq!(c.sinc_pi(&x), expected);
        assert_eq!(c.sinc_pi(&-&x), expected);
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
        assert_eq!(c.check(), Err(Status::INEXACT));
    }
    let x = Float::from(1.5);
    assert!(x.sinc_pi().is_sign_negative());
    assert_eq!(x.sinc_pi(), (-x).sinc_pi());
    Ok(())
}
