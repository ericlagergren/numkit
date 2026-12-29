//! Binary inverse circular functions in half-turns, including axes and sparse ratios.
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
    for line in include_str!("binary_atan_pi.txt").lines() {
        let (op, data) = line.split_once(' ').ok_or("missing operation")?;
        let row = data
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<Float>, _>>()?;
        let [inputs @ .., lo, hi] = row.as_slice() else {
            return Err("missing bracket".into());
        };
        for work in [
            Context::new(1)?.with_exponents(0, 0)?,
            Context::new(8)?.with_exponents(-3, 3)?,
            Context::BINARY32,
            Context::BINARY64,
            Context::BINARY128,
            Context::new(257)?,
        ] {
            for mode in MODES {
                let mut c = work.with_rounding(mode);
                let expected = c.round(lo);
                let flags = c.clear_status();
                assert!(expected.total_cmp(&c.round(hi)).is_eq());
                assert_eq!(flags, c.clear_status());
                assert!(flags.contains(Status::INEXACT | Status::ROUNDED));
                let actual = match (op, inputs) {
                    ("atanpi", [y, x]) if *x == Float::ONE => c.atan_pi(y),
                    ("atan2pi", [y, x]) => c.atan2_pi(y, x),
                    ("asinpi", [x]) => c.asin_pi(x),
                    ("acospi", [x]) => c.acos_pi(x),
                    _ => return Err("unknown operation".into()),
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
    assert_eq!(rows, 152);
    Ok(())
}

#[test]
fn signed_axes_origins_and_diagonals() -> Test {
    for left in [false, true] {
        for below in [false, true] {
            let zero = Float::ZERO.with_sign(below);
            let one = Float::ONE.with_sign(below);
            let inf = Float::INFINITY.with_sign(below);
            let x0 = Float::ZERO.with_sign(left);
            let x1 = Float::ONE.with_sign(left);
            let xi = Float::INFINITY.with_sign(left);
            let horizontal = if left { one.clone() } else { zero.clone() };
            let vertical = Float::from(0.5).with_sign(below);
            let diagonal = Float::from(if left { 0.75 } else { 0.25 }).with_sign(below);
            for (y, x, z) in [
                (&zero, &x0, &horizontal),
                (&zero, &x1, &horizontal),
                (&zero, &xi, &horizontal),
                (&one, &xi, &horizontal),
                (&one, &x0, &vertical),
                (&inf, &x1, &vertical),
                (&inf, &x0, &vertical),
                (&inf, &xi, &diagonal),
                (&one, &x1, &diagonal),
            ] {
                for work in [
                    Context::UNLIMITED,
                    Context::new(1)?.with_exponents(0, 0)?,
                    Context::new(3)?.with_exponents(0, 0)?,
                ] {
                    for mode in MODES {
                        let mut c = work.with_rounding(mode);
                        let expected = c.round(z);
                        let flags = c.clear_status();
                        assert!(c.atan2_pi(y, x).total_cmp(&expected).is_eq());
                        assert_eq!(c.status(), flags);
                    }
                }
            }
            assert!(zero.atan_pi().total_cmp(&zero).is_eq());
            assert_eq!(inf.atan_pi(), vertical);
            assert_eq!(one.atan2_pi(&x1), diagonal);
        }
    }
    Ok(())
}

#[test]
fn extreme_ratios_and_tininess() -> Test {
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT)?;
    let mut c = Context::DEFAULT.with_traps(Status::UNDERFLOW);
    let inexact = Status::INEXACT | Status::ROUNDED;
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        c.rounding = mode;
        for neg in [false, true] {
            let zero = Float::ZERO.with_sign(neg);
            let want = match (mode, neg) {
                (Rounding::Floor, true) => c.next_minus(&zero),
                (Rounding::Ceiling, false) => c.next_plus(&zero),
                _ => zero,
            };
            let y = tiny.clone().with_sign(neg);
            assert!(c.atan2_pi(&y, &huge).total_cmp(&want).is_eq());
            assert_eq!(c.check(), Err(Status::UNDERFLOW));
            assert_eq!(
                c.clear_status(),
                Status::SUBNORMAL | Status::UNDERFLOW | inexact
            );
            let one = Float::ONE.with_sign(neg);
            let toward_zero = (mode == Rounding::Ceiling) == neg;
            let want = if toward_zero {
                c.next_minus(&Float::ONE).with_sign(neg)
            } else {
                one
            };
            assert_eq!(c.atan2_pi(&y, &-&huge), want);
            assert_eq!(c.clear_status(), inexact);
        }
        let half = Float::from(0.5);
        let want = if mode == Rounding::Floor {
            c.next_minus(&half)
        } else {
            half.clone()
        };
        assert_eq!(c.atan2_pi(&huge, &tiny), want);
        assert_eq!(c.clear_status(), inexact);
        let want = if mode == Rounding::Ceiling {
            c.next_plus(&half)
        } else {
            half
        };
        assert_eq!(c.atan2_pi(&huge, &-&tiny), want);
        assert_eq!(c.clear_status(), inexact);
    }
    // The binary64 approximation of π is slightly low. At binary32
    // this rounds up to the smallest normal, with tininess before rounding.
    let x = Float::from_parts(false, BigUint::from(0x0019_21fb_5444_2d18u64), -177)?;
    let mut c = Context::BINARY32;
    assert_eq!(c.atan_pi(&x), Float::from_parts(false, BigUint::ONE, -126)?);
    assert_eq!(c.status(), Status::SUBNORMAL | Status::UNDERFLOW | inexact);
    Ok(())
}

#[test]
fn nan_precedence_and_limits() -> Test {
    let mut c = Context::DEFAULT;
    assert!(c.atan_pi(&Float::NAN).is_nan());
    assert_eq!(c.status(), Status::EMPTY);
    let z = c.atan2_pi(&Float::NAN, &-Float::SNAN);
    assert!(z.is_nan() && z.is_sign_negative());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.atan_pi(&Float::from(2)).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(c.atan_pi(&Float::ONE), Float::from(0.25));
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn wide_contexts_resolve_exact_axes_and_diagonals() -> Test {
    let y = Float::from(3);
    let x = -&y;
    for bits in [10_000_001, Context::MAX_PRECISION] {
        let mut c = Context::new(bits)?;
        assert_eq!(c.atan2_pi(&y, &x), Float::from(0.75));
        assert_eq!(c.atan2_pi(&y, &Float::ZERO), Float::from(0.5));
        assert_eq!(c.atan_pi(&Float::ONE), Float::from(0.25));
        assert_eq!(c.asin_pi(&Float::ONE), Float::from(0.5));
        assert_eq!(c.acos_pi(&-Float::ONE), Float::ONE);
        let zero = c.atan2_pi(&-Float::ZERO, &y);
        assert!(zero.is_zero() && zero.is_sign_negative());
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn rational_arcs_and_invalid_domains() -> Test {
    let half = Float::from(0.5);
    let mut exact = Context::UNLIMITED;
    for neg in [false, true] {
        let zero = Float::ZERO.with_sign(neg);
        let one = Float::ONE.with_sign(neg);
        assert!(zero.asin_pi().total_cmp(&zero).is_eq());
        assert_eq!(zero.acos_pi(), half);
        assert_eq!(exact.asin_pi(&one), half.clone().with_sign(neg));
        let endpoint = if neg { Float::ONE } else { Float::ZERO };
        assert!(exact.acos_pi(&one).total_cmp(&endpoint).is_eq());
        assert_eq!(exact.status(), Status::EMPTY);
        let mut small = Context::new(1)?.with_exponents(0, 0)?;
        let want = small.round(&half.clone().with_sign(neg));
        let flags = small.clear_status();
        assert!(small.asin_pi(&one).total_cmp(&want).is_eq());
        assert_eq!(small.status(), flags);
        for arc in [Context::asin_pi, Context::acos_pi] {
            assert!(arc(&mut exact, &half.clone().with_sign(neg)).is_nan());
            assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
            assert!(arc(&mut exact, &Float::NAN).is_nan());
            assert_eq!(exact.status(), Status::EMPTY);
            for input in [Float::SNAN, Float::INFINITY, Float::from(1.25)] {
                assert!(arc(&mut exact, &input.with_sign(neg)).is_nan());
                assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
            }
            for mut work in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
                assert!(arc(&mut work, &Float::from(0.25)).is_nan());
                assert_eq!(work.clear_status(), Status::INSUFFICIENT_STORAGE);
            }
        }
    }
    Ok(())
}

#[test]
fn arcs_near_zero_and_one() -> Test {
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT - 100)?;
    let near = Float::from_parts(false, (BigUint::ONE << 4096u32) - 1u8, -4096)?;
    let half = Float::from(0.5);
    let inexact = Status::INEXACT | Status::ROUNDED;
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        let mut c = Context::BINARY64
            .with_rounding(mode)
            .with_traps(Status::UNDERFLOW);
        for neg in [false, true] {
            let x = tiny.clone().with_sign(neg);
            let zero = Float::ZERO.with_sign(neg);
            let want = match (mode, neg) {
                (Rounding::Floor, true) => c.next_minus(&zero),
                (Rounding::Ceiling, false) => c.next_plus(&zero),
                _ => zero,
            };
            assert!(c.asin_pi(&x).total_cmp(&want).is_eq());
            assert_eq!(c.check(), Err(Status::UNDERFLOW));
            assert_eq!(
                c.clear_status(),
                Status::SUBNORMAL | Status::UNDERFLOW | inexact
            );
            let want = match (mode, neg) {
                (Rounding::Floor, false) => c.next_minus(&half),
                (Rounding::Ceiling, true) => c.next_plus(&half),
                _ => half.clone(),
            };
            assert_eq!(c.acos_pi(&x), want);
            assert_eq!(c.clear_status(), inexact);
            let want = if (mode == Rounding::Ceiling) == neg {
                c.next_minus(&half)
            } else {
                half.clone()
            };
            assert_eq!(c.asin_pi(&near.clone().with_sign(neg)), want.with_sign(neg));
            assert_eq!(c.clear_status(), inexact);
        }
        let want = if mode == Rounding::Floor {
            c.next_minus(&Float::ONE)
        } else {
            Float::ONE
        };
        assert_eq!(c.acos_pi(&-&near), want);
        assert_eq!(c.clear_status(), inexact);
    }
    // acos(1−2^-4096)/π is between 2^-2050 and 2^-2049.
    let mut c = Context::DEFAULT;
    let small = c.acos_pi(&near);
    assert!(small > Float::from_parts(false, BigUint::ONE, -2050)?);
    assert!(small < Float::from_parts(false, BigUint::ONE, -2049)?);
    assert_eq!(c.status(), inexact);
    Ok(())
}
