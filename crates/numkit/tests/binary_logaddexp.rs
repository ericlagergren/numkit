//! Binary log-sum-exp across large gaps, cancellation and gradual underflow.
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
fn independent_arb_and_mpfr() -> Test {
    let mut rows = 0;
    for line in include_str!("binary_logaddexp.txt").lines() {
        let [x, y, lo, hi]: [Float; 4] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "bad row")?;
        for work in [
            Context::new(8)?.with_exponents(-3, 3)?,
            Context::BINARY32,
            Context::BINARY64,
            Context::BINARY128,
            Context::new(257)?,
        ] {
            for mode in MODES {
                let mut c = work.with_rounding(mode);
                let expected = c.round(&lo);
                let flags = c.clear_status();
                assert!(expected.total_cmp(&c.round(&hi)).is_eq());
                assert_eq!(flags, c.clear_status());
                assert!(flags.contains(Status::INEXACT | Status::ROUNDED));
                let actual = c.logaddexp(&x, &y);
                assert!(
                    actual.total_cmp(&expected).is_eq(),
                    "{line} {c:?} got {actual}, expected {expected}"
                );
                assert_eq!(c.status(), flags, "{line} {c:?}");
            }
        }
        assert_eq!(x.logaddexp(&y), y.logaddexp(&x));
        rows += 1;
    }
    assert_eq!(rows, 30);
    Ok(())
}

#[test]
fn sparse_exponents_and_strict_directions() -> Test {
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT)?;
    let mut up = Context::DEFAULT.with_rounding(Rounding::Ceiling);
    let mut down = Context::DEFAULT.with_rounding(Rounding::Floor);
    for a in [Float::ONE, -Float::ONE, tiny.clone(), -&tiny] {
        assert_eq!(down.logaddexp(&a, &-&huge), a);
        assert_eq!(up.logaddexp(&a, &-&huge), up.next_plus(&a));
        let mut flags = Status::INEXACT | Status::ROUNDED;
        if a == -&tiny {
            // The exact magnitude is tiny even when rounded to the smallest normal.
            flags |= Status::SUBNORMAL | Status::UNDERFLOW;
        }
        assert_eq!(up.clear_status(), flags);
        assert_eq!(down.clear_status(), flags);
    }
    for x in [&huge, &-&huge] {
        assert_eq!(up.logaddexp(x, x), up.next_plus(x));
        assert_eq!(down.logaddexp(x, x), *x);
    }
    let log_two = down.logaddexp(&Float::ZERO, &Float::ZERO);
    assert_eq!(down.logaddexp(&tiny, &-&tiny), log_two);
    for c in [&mut up, &mut down] {
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    // The first gap underflows the working exponential. The second
    // also exceeds the shortcut threshold, with the same strict result.
    for gap in [Float::from(MAX_EXPONENT), huge] {
        let mut c = Context::BINARY64
            .with_rounding(Rounding::Ceiling)
            .with_traps(Status::UNDERFLOW);
        let y = c.logaddexp(&-gap, &Float::ZERO);
        assert_eq!(y, c.next_plus(&Float::ZERO));
        assert_eq!(c.check(), Err(Status::UNDERFLOW));
        assert_eq!(
            c.clear_status(),
            Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED
        );
    }
    Ok(())
}

#[test]
fn specials_and_exact_context() {
    let mut c = Context::UNLIMITED;
    let negative = -Float::INFINITY;
    for a in [Float::ONE, -Float::ZERO, negative.clone(), Float::INFINITY] {
        assert!(c.logaddexp(&a, &negative).total_cmp(&a).is_eq());
        assert_eq!(c.logaddexp(&Float::INFINITY, &a), Float::INFINITY);
    }
    assert!(c.logaddexp(&Float::INFINITY, &Float::NAN).is_nan());
    assert_eq!(c.status(), Status::EMPTY);
    assert!(c.logaddexp(&Float::SNAN, &Float::INFINITY).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.logaddexp(&Float::ZERO, &Float::ZERO).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
}

#[test]
fn compact_logaddexp_at_maximum_precision() -> Test {
    let mut c = Context::new(Context::MAX_PRECISION)?;
    let huge = Float::from_parts(true, BigUint::ONE, MAX_EXPONENT)?;
    assert_eq!(c.logaddexp(&Float::ONE, &huge), Float::ONE);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(c.logaddexp(&Float::ONE, &-Float::INFINITY), Float::ONE);
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}

#[test]
#[cfg(target_pointer_width = "64")]
fn logaddexp_reports_unavailable_workspace() -> Test {
    let p = Context::MAX_PRECISION;
    if Vec::<u64>::new().try_reserve_exact(p / 64).is_ok() {
        return Ok(());
    }
    let mut c = Context::new(p)?;
    assert!(c.logaddexp(&Float::ZERO, &Float::ZERO).is_nan());
    assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
