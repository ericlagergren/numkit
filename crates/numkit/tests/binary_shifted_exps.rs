//! Independent enclosures and exact cases for 2^x−1, 10^x and 10^x−1.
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
    for line in include_str!("binary_shifted_exps.txt")
        .lines()
        .chain(include_str!("binary_exp10.txt").lines())
    {
        let (base, row) = line.split_once(' ').ok_or("missing base")?;
        let [x, lo, hi]: [Float; 3] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "bad row")?;
        let exp = match base {
            "2" => Context::exp2m1,
            "10" => Context::exp10m1,
            "exp10" => Context::exp10,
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
                let got = exp(&mut c, &x);
                assert!(
                    got.total_cmp(&want).is_eq(),
                    "{base} {x} {c:?} got {got} expected {want}"
                );
                assert_eq!(c.status(), flags, "{base} {x} {c:?}");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 60 + 78);
    Ok(())
}

#[test]
fn integer_powers_and_midpoints() -> Test {
    for n in [1u32, 2, 3, 4, 19, 255, 4096] {
        let mask = (BigUint::ONE << n) - 1u8;
        let pos = Float::from_parts(false, mask.clone(), 0)?;
        let neg = Float::from_parts(true, mask, -i64::from(n))?;
        let ten = Float::from_parts(false, BigUint::from(10u8).pow(n) - 1u8, 0)?;
        let mut c = Context::UNLIMITED;
        let x = Float::from(n);
        assert_eq!(c.exp2m1(&x), pos);
        assert_eq!(c.exp2m1(&-&x), neg);
        assert_eq!(c.exp10m1(&x), ten);
        assert_eq!(c.status(), Status::EMPTY);
        for mode in MODES {
            // For n=4 and base two or n=1 and base ten, p=3 is a midpoint.
            for work in [Context::new(3)?, Context::BINARY32] {
                let mut c = work.with_rounding(mode);
                let want = c.round(&pos);
                let flags = c.clear_status();
                assert_eq!(c.exp2m1(&x), want);
                assert_eq!(c.clear_status(), flags);
                let want = c.round(&neg);
                let flags = c.clear_status();
                assert_eq!(c.exp2m1(&-&x), want);
                assert_eq!(c.clear_status(), flags);
                let want = c.round(&ten);
                let flags = c.clear_status();
                assert_eq!(c.exp10m1(&x), want);
                assert_eq!(c.clear_status(), flags);
            }
        }
    }
    assert_eq!(Float::from(3).exp2m1(), Float::from(7));
    assert_eq!(Float::from(2).exp10m1(), Float::from(99));
    Ok(())
}

#[test]
fn sparse_exponents_and_tininess() -> Test {
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let k = Float::from(MAX_EXPONENT);
    let mut c = Context::new(64)?.with_rounding(Rounding::Floor);
    assert_eq!(c.exp2m1(&k), c.next_minus(&huge));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.exp2m1(&k), huge);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);

    // Nonintegral input requiring all 64 squarings.
    let x = Float::from_parts(false, BigUint::from((2 * MAX_EXPONENT - 1) as u64), -1)?;
    let v = c.exp2m1(&x);
    assert!(v < huge && v > Float::from_parts(false, BigUint::ONE, MAX_EXPONENT - 1)?);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    assert_eq!(c.exp10m1(&x), Float::INFINITY);
    let overflow = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    assert_eq!(c.clear_status(), overflow);
    for exp in [Context::exp2m1, Context::exp10m1] {
        c.rounding = Rounding::Floor;
        assert_eq!(exp(&mut c, &huge), c.next_minus(&Float::INFINITY));
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(exp(&mut c, &-&huge), -Float::ONE);
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        c.rounding = Rounding::Ceiling;
        assert_eq!(exp(&mut c, &huge), Float::INFINITY);
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(exp(&mut c, &-&huge), c.next_plus(&-Float::ONE));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    // Both values are just above −1, which has the smallest
    // normal magnitude here. Tininess is detected before rounding.
    let mut c = Context::new(8)?.with_exponents(0, 3)?;
    for exp in [Context::exp2m1, Context::exp10m1] {
        for n in [-13, -14] {
            assert_eq!(exp(&mut c, &Float::from(n)), -Float::ONE);
            assert_eq!(
                c.clear_status(),
                Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED
            );
        }
    }
    assert_eq!(
        c.exp2m1(&-Float::ONE),
        Float::from_parts(true, BigUint::ONE, -1)?
    );
    assert_eq!(c.clear_status(), Status::SUBNORMAL);
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT - 100)?;
    let mut c = Context::DEFAULT.with_traps(Status::UNDERFLOW);
    for exp in [Context::exp2m1, Context::exp10m1] {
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
                assert!(exp(&mut c, &x).total_cmp(&want).is_eq());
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
    let half = Float::from_parts(false, BigUint::ONE, -1)?;
    for exp in [Context::exp2m1, Context::exp10m1] {
        let mut c = Context::UNLIMITED;
        for x in [Float::ZERO, -Float::ZERO, Float::INFINITY] {
            assert!(exp(&mut c, &x).total_cmp(&x).is_eq());
        }
        assert!(exp(&mut c, &Float::NAN).is_nan());
        assert_eq!(exp(&mut c, &-Float::INFINITY), -Float::ONE);
        assert_eq!(c.status(), Status::EMPTY);
        assert!(exp(&mut c, &Float::SNAN).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
            assert!(exp(&mut c, &half).is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    let mut c = Context::UNLIMITED;
    assert!(c.exp10m1(&-Float::ONE).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn direct_powers_and_midpoints() -> Test {
    assert_eq!(Float::from(3).exp10(), Float::from(1000));
    for n in [1u32, 2, 3, 10, 11, 12, 19, 255, 4096] {
        let x = Float::from(n);
        let full = Float::from_parts(false, BigUint::from(10u8).pow(n), 0)?;
        let mut exact = Context::UNLIMITED;
        assert_eq!(exact.exp10(&x), full);
        assert_eq!(exact.clear_status(), Status::EMPTY);
        assert!(exact.exp10(&-&x).is_nan());
        assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
        // p = bitlength(5^n) − 1 is a midpoint. At p = 2n the
        // integer path starts. Exercise both sides of that transition
        // through n = 255 without running the series at 8,191 bits.
        let split = 2 * n as usize;
        let transition = [split - 1, split];
        let mut widths = vec![full.precision() - 1, full.precision(), 24];
        if n <= 255 {
            widths.extend(transition);
        }
        for p in widths {
            for mode in MODES {
                let mut c = Context::new(p)?.with_rounding(mode);
                let expected = c.round(&full);
                let status = c.clear_status();
                assert_eq!(c.exp10(&x), expected, "n={n} p={p} {mode:?}");
                assert_eq!(c.clear_status(), status);
            }
        }
    }
    Ok(())
}

#[test]
fn wide_context_powers_and_range_limits() -> Test {
    let mut c = Context::new(Context::MAX_PRECISION)?.with_exponents(-32, 32)?;
    let x = Float::from(3);
    assert_eq!(c.exp2m1(&x), Float::from(7));
    assert_eq!(c.exp10(&x), Float::from(1000));
    assert_eq!(c.exp10m1(&x), Float::from(999));
    assert_eq!(c.exp2m1(&Float::from(33)), Float::from((1_u64 << 33) - 1));
    assert_eq!(c.status(), Status::EMPTY);

    // This exponent falls below the integer-power cutoff. The result
    // overflows the exponent range before any large allocation is needed.
    let x = Float::from(Context::MAX_PRECISION / 4);
    for exp in [Context::exp2m1, Context::exp10, Context::exp10m1] {
        assert_eq!(exp(&mut c, &x), Float::INFINITY);
        assert_eq!(
            c.clear_status(),
            Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
    }
    Ok(())
}

#[test]
fn exp2m1_first_overflowing_power() -> Test {
    for p in [3, 33] {
        for mode in MODES {
            let mut c = Context::new(p)?
                .with_exponents(-32, 32)?
                .with_rounding(mode);
            for n in [32, 33, 34] {
                let exact = Float::from((1_u64 << n) - 1);
                let value = c.round(&exact);
                let flags = c.clear_status();
                assert_eq!(c.exp2m1(&Float::from(n)), value, "n={n} p={p} {mode:?}");
                assert_eq!(c.clear_status(), flags, "n={n} p={p} {mode:?}");
            }
        }
    }

    // The exponent is above the first overflowing integer power, while
    // the subtraction still places the result below 2^33.
    let x = Float::from_parts(false, (BigUint::from(33_u32) << 60) + 1_u8, -60)?;
    let mut c = Context::new(40)?.with_exponents(-32, 32)?;
    assert_eq!(c.exp2m1(&x), Float::from((1_u64 << 33) - 1));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);

    let max = Float::from_parts(false, BigUint::from(4095_u32), MAX_EXPONENT - 11)?;
    for mode in [Rounding::Floor, Rounding::Down, Rounding::ZeroFiveUp] {
        let mut c = Context::new(12)?.with_rounding(mode);
        let x = Float::from(MAX_EXPONENT + 1);
        assert_eq!(c.exp2m1(&x), max);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        let x = Float::from(MAX_EXPONENT + 2);
        assert_eq!(c.exp2m1(&x), max);
        assert_eq!(
            c.clear_status(),
            Status::INEXACT | Status::ROUNDED | Status::OVERFLOW
        );
    }
    Ok(())
}

#[test]
fn direct_special_sparse_and_tiny() -> Test {
    let mut c = Context::UNLIMITED;
    for zero in [Float::ZERO, -Float::ZERO] {
        assert_eq!(c.exp10(&zero), Float::ONE);
    }
    assert_eq!(c.exp10(&Float::INFINITY), Float::INFINITY);
    assert!(c.exp10(&-Float::INFINITY).total_cmp(&Float::ZERO).is_eq());
    assert!(c.exp10(&Float::NAN).is_nan());
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert!(c.exp10(&Float::SNAN).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for mut work in [c, Context::new(Context::MAX_PRECISION)?] {
        assert!(work.exp10(&Float::from(0.5)).is_nan());
        assert_eq!(work.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT)?;
    let tiny = Float::from_parts(
        false,
        BigUint::ONE,
        -MAX_EXPONENT - Context::MAX_PRECISION as i64,
    )?;
    let rounded = Status::INEXACT | Status::ROUNDED;
    let underflow = rounded | Status::UNDERFLOW | Status::SUBNORMAL;
    let mut c = Context::new(8)?
        .with_exponents(0, 3)?
        .with_traps(Status::UNDERFLOW);
    assert_eq!(c.exp10(&-&tiny), Float::ONE);
    assert_eq!(c.check(), Err(Status::UNDERFLOW));
    assert_eq!(c.clear_status(), underflow);
    let mut c = Context::BINARY64.with_rounding(Rounding::Floor);
    assert_eq!(c.exp10(&-&tiny), c.next_minus(&Float::ONE));
    assert_eq!(c.clear_status(), rounded);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.exp10(&tiny), c.next_plus(&Float::ONE));
    assert_eq!(c.clear_status(), rounded);
    for x in [
        Float::from(MAX_EXPONENT - 1),
        Float::from(MAX_EXPONENT),
        huge,
    ] {
        let mut c = Context::DEFAULT.with_rounding(Rounding::Floor);
        assert_eq!(c.exp10(&x), c.next_minus(&Float::INFINITY));
        assert_eq!(c.clear_status(), rounded | Status::OVERFLOW);
        assert_eq!(c.exp10(&-&x), Float::ZERO);
        assert_eq!(c.clear_status(), underflow);
        c.rounding = Rounding::Ceiling;
        assert_eq!(c.exp10(&x), Float::INFINITY);
        assert_eq!(c.clear_status(), rounded | Status::OVERFLOW);
        assert_eq!(c.exp10(&-x), c.next_plus(&Float::ZERO));
        assert_eq!(c.clear_status(), underflow);
    }
    Ok(())
}
