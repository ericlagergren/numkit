//! Independent enclosures and exact cases for log2(1+x) and log10(1+x).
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
fn independent_arb_and_mpfr() -> Test {
    let mut rows = 0;
    for line in include_str!("binary_shifted_logs.txt").lines() {
        let (base, row) = line.split_once(' ').ok_or("missing base")?;
        let [x, lo, hi]: [Float; 3] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "bad row")?;
        let log = match base {
            "2" => Context::log2p1,
            "10" => Context::log10p1,
            _ => return Err("bad base".into()),
        };
        for work in [
            Context::new(8)?.with_exponents(-3, 3)?,
            Context::BINARY32,
            Context::BINARY64,
            Context::BINARY128,
            Context::new(257)?,
        ] {
            for mode in MODES {
                let mut c = work.with_rounding(mode);
                let want = c.round(&lo);
                let flags = c.clear_status();
                assert!(want.total_cmp(&c.round(&hi)).is_eq());
                assert_eq!(flags, c.clear_status());
                assert!(flags.contains(Status::INEXACT | Status::ROUNDED));
                let got = log(&mut c, &x);
                assert!(
                    got.total_cmp(&want).is_eq(),
                    "{base} {x} {c:?} got {got} expected {want}"
                );
                assert_eq!(c.status(), flags, "{base} {x} {c:?}");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 50);
    Ok(())
}

#[test]
fn exact_powers_before_rounding() -> Test {
    for n in [1u32, 3, 257, 4096] {
        let mask = (BigUint::ONE << n) - 1u8;
        let pos = Float::from_parts(false, mask.clone(), 0)?;
        let neg = Float::from_parts(true, mask, -i64::from(n))?;
        let ten = Float::from_parts(false, BigUint::from(10u8).pow(n) - 1u8, 0)?;
        let mut c = Context::UNLIMITED;
        assert_eq!(c.log2p1(&pos), Float::from(n));
        assert_eq!(c.log2p1(&neg), -Float::from(n));
        assert_eq!(c.log10p1(&ten), Float::from(n));
        assert_eq!(c.status(), Status::EMPTY);
        for mode in MODES {
            let mut c = Context::new(3)?.with_rounding(mode);
            let want = c.round(&Float::from(n));
            let flags = c.clear_status();
            assert_eq!(c.log2p1(&pos), want);
            assert_eq!(c.clear_status(), flags);
            assert_eq!(c.log10p1(&ten), want);
            assert_eq!(c.clear_status(), flags);
        }
    }
    assert_eq!(Float::from(3).log2p1(), Float::from(2));
    assert_eq!(Float::from(99).log10p1(), Float::from(2));
    Ok(())
}

#[test]
fn sparse_exponents_and_tininess() -> Test {
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let mut c = Context::new(64)?.with_rounding(Rounding::Floor);
    let k = Float::from(MAX_EXPONENT);
    assert_eq!(c.log2p1(&huge), k);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.log2p1(&huge), c.next_plus(&k));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    let value = c.log10p1(&huge);
    assert!(value > Float::from(MAX_EXPONENT * 3 / 10) && value < Float::from(MAX_EXPONENT / 3));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT - 100)?;
    let mut c = Context::DEFAULT.with_traps(Status::UNDERFLOW);
    for log in [Context::log2p1, Context::log10p1] {
        for mode in [Rounding::Floor, Rounding::Ceiling] {
            c.rounding = mode;
            for x in [tiny.clone(), -&tiny] {
                let zero = if x.is_sign_negative() {
                    -Float::ZERO
                } else {
                    Float::ZERO
                };
                let want = match (mode, x.is_sign_negative()) {
                    (Rounding::Floor, true) => c.next_minus(&zero),
                    (Rounding::Ceiling, false) => c.next_plus(&zero),
                    _ => zero,
                };
                assert!(log(&mut c, &x).total_cmp(&want).is_eq());
                assert_eq!(c.check(), Err(Status::UNDERFLOW));
                assert_eq!(
                    c.clear_status(),
                    Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED
                );
            }
        }
    }
    Ok(())
}

#[test]
fn special_values_and_storage_limits() -> Test {
    for log in [Context::log2p1, Context::log10p1] {
        let mut c = Context::UNLIMITED;
        for x in [Float::ZERO, -Float::ZERO, Float::INFINITY] {
            assert!(log(&mut c, &x).total_cmp(&x).is_eq());
        }
        assert!(log(&mut c, &Float::NAN).is_nan());
        assert_eq!(c.status(), Status::EMPTY);
        assert_eq!(log(&mut c, &-Float::ONE), -Float::INFINITY);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        for x in [Float::SNAN, -Float::INFINITY, Float::from(-2)] {
            assert!(log(&mut c, &x).is_nan());
            assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        }
        for mut c in [Context::UNLIMITED, Context::new(MAX_PRECISION)?] {
            assert!(log(&mut c, &Float::from(2)).is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}
