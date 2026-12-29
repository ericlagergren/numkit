//! Binary sine and cosine in half-turns against MPFR and Arb enclosures.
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
fn independent_intervals() -> Test {
    let mut rows = 0;
    for line in include_str!("binary_sin_cos_pi.txt").lines() {
        let (op, values) = line.split_once(' ').ok_or("missing operation")?;
        let [x, lo, hi]: [Float; 3] = values
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid half-turn row")?;
        for work in [
            Context::new(2)?.with_exponents(-3, 3)?,
            Context::new(8)?,
            Context::BINARY32,
            Context::BINARY64,
            Context::BINARY128,
            Context::new(257)?,
        ] {
            for mode in MODES {
                let mut c = work.with_rounding(mode);
                let expected = c.round(&lo);
                let status = c.clear_status();
                assert_eq!(expected, c.round(&hi));
                assert_eq!(status, c.clear_status());
                assert!(status.contains(Status::INEXACT | Status::ROUNDED));
                let actual = match op {
                    "sinpi" => c.sin_pi(&x),
                    "cospi" => c.cos_pi(&x),
                    _ => return Err("unknown operation".into()),
                };
                assert_eq!(actual, expected, "{op} x={x} {c:?}");
                assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
                assert_eq!(c.status(), status, "{op} x={x} {c:?}");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 100);
    Ok(())
}

#[test]
fn cubic_correction_changes_rounding_and_tininess() -> Test {
    // πx > 2^-24 > sin(πx) = cos(πy), with y = 1/2 − x.
    let x: Float = "0x517cc1b727220a94ffp-96".parse()?;
    let y: Float = "0x7fffffae833e48d8ddf56b01p-96".parse()?;
    let z: Float = "0x1p-24".parse()?;
    let mut c = Context::new(8)?.with_rounding(Rounding::Floor);
    let predecessor = c.next_minus(&z);
    assert_eq!(c.sin_pi(&x), predecessor);
    assert_eq!(c.cos_pi(&y), predecessor);
    let rounded = Status::INEXACT | Status::ROUNDED;
    assert_eq!(c.clear_status(), rounded);
    let mut c = Context::new(8)?
        .with_exponents(-24, 8)?
        .with_traps(Status::UNDERFLOW);
    let tiny = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
    assert_eq!(c.sin_pi(&x), z);
    assert_eq!(c.check(), Err(Status::UNDERFLOW));
    assert_eq!(c.clear_status(), tiny);
    assert_eq!(c.sin_pi(&-x), -&z);
    assert_eq!(c.clear_status(), tiny);
    assert_eq!(c.cos_pi(&y), z);
    assert_eq!(c.clear_status(), tiny);
    let mut c = c.with_rounding(Rounding::Floor);
    assert_eq!(c.cos_pi(&-y), c.next_minus(&z));
    assert_eq!(c.clear_status(), tiny);
    Ok(())
}

#[test]
fn sparse_exponents() -> Test {
    let x = Float::from_parts(
        false,
        BigUint::ONE,
        -MAX_EXPONENT - Context::MAX_PRECISION as i64,
    )?;
    let mut c = Context::new(53)?.with_rounding(Rounding::Floor);
    let rounded = Status::INEXACT | Status::ROUNDED;
    let tiny = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
    assert_eq!(c.cos_pi(&x), c.next_minus(&Float::ONE));
    assert_eq!(c.clear_status(), rounded);
    let y = c.sin_pi(&x);
    assert!(y.is_zero() && !y.is_sign_negative());
    assert_eq!(c.clear_status(), tiny);
    assert_eq!(c.sin_pi(&-&x), c.next_minus(&Float::ZERO));
    assert_eq!(c.clear_status(), tiny);
    let mut c = c.with_rounding(Rounding::Ceiling);
    assert_eq!(c.cos_pi(&-&x), Float::ONE);
    assert_eq!(c.clear_status(), rounded);
    assert_eq!(c.sin_pi(&x), c.next_plus(&Float::ZERO));
    assert_eq!(c.clear_status(), tiny);
    Ok(())
}

#[test]
fn axes_and_limits() -> Test {
    let mut c = Context::UNLIMITED;
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let odd = Float::from_parts(false, (BigUint::ONE << 4096usize) + 1u8, 0)?;
    for (x, value) in [
        (Float::ZERO, Float::ONE),
        (huge, Float::ONE),
        (odd.clone(), -Float::ONE),
    ] {
        for y in [x.clone(), -x] {
            assert_eq!(c.cos_pi(&y), value);
            let z = c.sin_pi(&y);
            assert!(z.is_zero());
            assert_eq!(z.is_sign_negative(), y.is_sign_negative());
        }
    }
    for (x, value) in [
        (Float::from(0.5), Float::ONE),
        (odd + Float::from(0.5), -Float::ONE),
    ] {
        assert_eq!(c.sin_pi(&x), value);
        assert_eq!(c.sin_pi(&-&x), -value);
        for y in [x.clone(), -x] {
            let z = c.cos_pi(&y);
            assert!(z.is_zero() && !z.is_sign_negative());
        }
    }
    assert_eq!(c.clear_status(), Status::EMPTY);
    for op in [Context::sin_pi, Context::cos_pi] {
        assert!(op(&mut c, &Float::NAN).is_nan());
        assert_eq!(c.clear_status(), Status::EMPTY);
        for x in [Float::SNAN, Float::INFINITY, -Float::INFINITY] {
            assert!(op(&mut c, &x).is_nan());
            assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        }
        for mut exhausted in [c, Context::new(Context::MAX_PRECISION)?] {
            assert!(op(&mut exhausted, &Float::from(0.25)).is_nan());
            assert_eq!(exhausted.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}
