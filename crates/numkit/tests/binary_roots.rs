//! Integer certificates and independent Arb enclosures for binary roots.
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
fn independent_powers_including_maximum_degrees() -> Test {
    let mut rows = 0;
    for line in include_str!("binary_roots.txt").lines() {
        let [x, m, n, lo, hi]: [&str; 5] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let x: Float = x.parse()?;
        let m = m.parse()?;
        let n = n.parse()?;
        let lo = lo.parse()?;
        let hi = hi.parse()?;
        for work in [
            Context::new(8)?.with_exponents(-3, 3)?,
            Context::BINARY32,
            Context::BINARY64,
            Context::BINARY128,
            Context::new(257)?,
        ] {
            for mode in MODES {
                if cfg!(debug_assertions)
                    && !matches!(work.precision(), 8 | 53)
                    && mode != Rounding::HalfEven
                {
                    continue;
                }
                let mut c = work.with_rounding(mode);
                let expected = c.round(&lo);
                let flags = c.clear_status();
                assert_eq!(expected, c.round(&hi));
                assert_eq!(flags, c.clear_status());
                assert!(flags.contains(Status::INEXACT | Status::ROUNDED));
                let actual = match m {
                    1 => c.nth_root(&x, n),
                    -1 => c.recip_nth_root(&x, n),
                    _ => c.pow_ratio(&x, m, n),
                };
                assert!(
                    actual.total_cmp(&expected).is_eq(),
                    "{line} {c:?} got {actual}, expected {expected}"
                );
                assert_eq!(c.status(), flags, "{line} {c:?}");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 43);
    Ok(())
}

#[test]
fn adjacent_inputs_at_a_midpoint_on_both_paths() -> Test {
    // At p=8 the integer path covers n≤9. For larger n the trial
    // powers straddling this midpoint must be compared again at higher precision.
    for n in [9u32, 10, 11] {
        for t in [257u32, 259] {
            let center = BigUint::from(t).pow(n) << 120usize;
            let midpoint = Float::from_parts(false, t.into(), -8)?;
            let delta = Float::from_parts(false, BigUint::ONE, -11)?;
            for (a, oracle) in [
                (&center - 1u8, &midpoint - &delta),
                (center.clone(), midpoint.clone()),
                (&center + 1u8, &midpoint + &delta),
            ] {
                let negative = n % 2 != 0;
                let x = Float::from_parts(negative, a, -8 * i64::from(n) - 120)?;
                let oracle = oracle.with_sign(negative);
                for mode in MODES {
                    let mut c = Context::new(8)?.with_rounding(mode);
                    let expected = c.round(&oracle);
                    c.clear_status();
                    assert_eq!(c.nth_root(&x, n), expected, "{n} {x} {mode:?}");
                    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn domains_and_exact_roots() -> Test {
    let mut c = Context::UNLIMITED;
    assert_eq!(c.nth_root(&Float::from(-243), 5), Float::from(-3));
    assert_eq!(c.pow_ratio(&Float::from(-27), 4, 6), Float::from(9));
    assert_eq!(c.pow_ratio(&Float::from(-8), -6, 18), Float::from(-0.5));
    assert_eq!(
        c.pow_ratio(&Float::from(-2), i32::MIN, 1 << 31),
        Float::from(-0.5)
    );
    assert_eq!(c.pow_ratio(&Float::ONE, i32::MIN, u32::MAX), Float::ONE);
    assert_eq!(c.pow_ratio(&Float::INFINITY, 0, 1), Float::ONE);
    assert!(c.nth_root(&Float::NAN, 0).is_nan());
    assert_eq!(c.status(), Status::EMPTY);
    for (x, m, n) in [
        (Float::from(3), 1, 0),
        (Float::ZERO, 0, 1),
        (-Float::ONE, 2, 4),
        (-Float::INFINITY, 1, 2),
        (Float::from(2), 1, 3),
        (Float::from(27), -1, 3),
        (Float::SNAN, 1, 3),
    ] {
        assert!(c.pow_ratio(&x, m, n).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for negative in [false, true] {
        let zero = Float::ZERO.with_sign(negative);
        let inf = Float::INFINITY.with_sign(negative);
        assert!(c.nth_root(&zero, 2).total_cmp(&zero).is_eq());
        assert!(c.recip_nth_root(&inf, 3).total_cmp(&zero).is_eq());
        assert_eq!(c.nth_root(&inf, 3), inf);
        assert_eq!(c.status(), Status::EMPTY);
        assert_eq!(c.recip_nth_root(&zero, 2), inf);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    }
    assert_eq!(Float::from(81).nth_root(4), Float::from(3));
    assert_eq!(Float::from(4).recip_nth_root(2), Float::from(0.5));
    assert_eq!(Float::from(-32).pow_ratio(2, 5), Float::from(4));
    Ok(())
}

#[test]
fn sparse_exponents_and_deferred_traps() -> Test {
    let mut c = Context::UNLIMITED;
    for sign in [-1i64, 1] {
        let x = Float::from_parts(false, BigUint::ONE, sign * MAX_EXPONENT)?;
        let result = Float::from_parts(false, BigUint::ONE, sign * (MAX_EXPONENT / 27) * 17)?;
        assert_eq!(c.pow_ratio(&x, 17, 27), result);
        let sparse = Float::from_parts(false, BigUint::ONE, sign * i64::from(u32::MAX))?;
        assert_eq!(
            c.nth_root(&sparse, u32::MAX),
            Float::from_parts(false, BigUint::ONE, sign)?
        );
    }
    assert_eq!(c.status(), Status::EMPTY);
    let mut c = Context::new(3)?
        .with_exponents(-3, 3)?
        .with_traps(Status::UNDERFLOW | Status::OVERFLOW);
    let normal = Float::from_parts(false, BigUint::ONE, -15)?;
    let subnormal = Float::from_parts(false, BigUint::ONE, -20)?;
    assert_eq!(c.nth_root(&subnormal, 5), Float::from(0.0625));
    assert_eq!(c.clear_status(), Status::SUBNORMAL);
    let x = normal - Float::from_parts(false, BigUint::ONE, -30)?;
    assert_eq!(c.nth_root(&x, 5), Float::from(0.125));
    assert_eq!(c.check(), Err(Status::UNDERFLOW));
    assert_eq!(
        c.clear_status(),
        Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED
    );
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    assert_eq!(c.pow_ratio(&huge, i32::MAX, 1), Float::INFINITY);
    assert_eq!(c.check(), Err(Status::OVERFLOW));
    assert_eq!(c.pow_ratio(&huge, i32::MIN, 1), Float::ZERO);
    assert_eq!(c.check(), Err(Status::OVERFLOW | Status::UNDERFLOW));
    Ok(())
}

#[test]
fn exact_power_beyond_ten_million_bits() -> Test {
    // An odd 10,000,001-bit integer stays exact even though its bit
    // length exceeds the unrelated fixed-point precision limit.
    let x = Float::from_parts(false, (BigUint::ONE << 10_000_000usize) + 1u8, 0)?;
    for mut c in [Context::UNLIMITED, Context::new(x.precision())?] {
        assert_eq!(c.pow_ratio(&x, 1, 1), x);
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn small_precision_does_not_expand_huge_powers() -> Test {
    // At 16 bits these significands come from (m/n) log2(3)
    // evaluated at 80 decimal places, rounded to nearest.
    let mut c = Context::new(16)?;
    for (m, n, sig, exp) in [
        (i32::MAX, 1, 43445u32, 3_403_681_051i64),
        (i32::MIN, 1, 32953u32, -3_403_681_053i64),
        (i32::MAX, 2, 53359u32, 1_701_840_525i64),
        (i32::MIN, 3, 32830u32, -1_134_560_351i64),
    ] {
        let expected = Float::from_parts(false, BigUint::from(sig), exp - 15)?;
        assert_eq!(c.pow_ratio(&Float::from(3), m, n), expected);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
#[cfg(target_pointer_width = "64")]
fn rational_power_reports_unavailable_workspace() -> Test {
    let quarter = Context::MAX_PRECISION / 4;
    if Vec::<u64>::new().try_reserve_exact(quarter / 64).is_ok() {
        return Ok(());
    }
    let two = Float::from(2);
    // A square root at one-quarter capacity is eligible for the direct
    // radicand path. At full capacity it uses trial comparisons.
    for p in [quarter, Context::MAX_PRECISION] {
        let mut c = Context::new(p)?;
        assert!(c.pow_ratio(&two, 1, 2).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(c.pow_ratio(&two, -1, 2).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(c.pow_ratio(&Float::from(81), 1, 4), Float::from(3));
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}
