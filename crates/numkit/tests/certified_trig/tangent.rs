//! Tangent projection, uncertain denominators and signed limits.

use numkit::{Context, Decimal, Rounding, Status};

use super::{MODES, Test, reference};

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("../certified_tangent.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (expected, flags) = reference(fields.next().unwrap())?;
            assert_eq!(
                cx.tan_certified(&x).to_string(),
                expected,
                "tan({x}) {mode:?}"
            );
            assert_eq!(cx.clear_status(), flags, "tan({x}) {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 1240);
    Ok(())
}

#[test]
fn endpoints_and_limits() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for (arg, exp, flags) in [
        ("-0.000", -3, Status::EMPTY),
        ("-0e-1234", -4, Status::CLAMPED),
        ("0e1234", -2, Status::CLAMPED),
    ] {
        let x: Decimal = arg.parse()?;
        let z = cx.tan_certified_with_limit(&x, 0);
        assert!(z.is_zero());
        assert_eq!(z.is_sign_negative(), x.is_sign_negative());
        assert_eq!(z.exponent(), exp);
        assert_eq!(cx.clear_status(), flags);
    }
    for (arg, want, flags) in [
        ("NaN7", "NaN7", Status::EMPTY),
        ("-sNaN8", "-NaN8", Status::INVALID_OPERATION),
        ("Infinity", "NaN", Status::INVALID_OPERATION),
        ("-Infinity", "NaN", Status::INVALID_OPERATION),
    ] {
        let x = arg.parse()?;
        assert_eq!(cx.tan_certified_with_limit(&x, 0).to_string(), want);
        assert_eq!(cx.clear_status(), flags);
    }
    let huge = "1e1572865".parse()?;
    assert!(cx.tan_certified(&huge).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(cx.tan_certified_with_limit(&Decimal::ONE, 3).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    for mut cx in [Context::UNLIMITED, Context::new(100_001)?] {
        assert!(
            cx.tan_certified_with_limit(&Decimal::ONE, usize::MAX)
                .is_nan()
        );
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn both_sides_of_a_pole() -> Test {
    let prefix = "1.57079632679489661923132169163975144209858469968755291048747229615";
    for (last, expected) in [("3", "1.10108e66"), ("4", "-1.08936e67")] {
        let x = format!("{prefix}{last}").parse()?;
        let mut cx = Context::new(6)?.with_traps(Status::INEXACT | Status::INSUFFICIENT_STORAGE);
        // Nearest sine rounds to one before even the sign of the
        // denominator can be proved. No false divide-by-zero signal.
        assert_eq!(cx.sin_certified_with_limit(&x, 32), Decimal::ONE);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        assert!(cx.cos_certified_with_limit(&x, 32).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        cx.raise(Status::UNDERFLOW);
        assert_eq!(
            cx.checked(|c| c.tan_certified_with_limit(&x, 32)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
        assert_eq!(
            cx.clear_status(),
            Status::UNDERFLOW | Status::INSUFFICIENT_STORAGE
        );
        // At 96 places the cosine is known, but ceiling sine needs
        // roughly twice as many places. The quotient already decides.
        cx.rounding = Rounding::Ceiling;
        assert!(cx.sin_certified_with_limit(&x, 96).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(cx.cos_certified_with_limit(&x, 96).is_finite());
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        let t = cx.tan_certified_with_limit(&x, 96);
        assert_eq!(t, expected.parse()?);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn tiny_outward_correction() -> Test {
    // t² < tan²(t) < (8t/7)² for 0 < t < 1/2. Integrating from 0
    // to 3 × 10^-n bounds the correction by 9 and 12 × 10^(-3n).
    for n in [32, 250] {
        let u = Decimal::new(3, n);
        let mut exact = Context::UNLIMITED;
        let left = exact.add(&u, &Decimal::new(9, 3 * n));
        let right = exact.add(&u, &Decimal::new(12, 3 * n));
        assert!(u < left && left < right);
        for mode in MODES {
            for p in [1, 3, 7, 19] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                for (x, lo, hi) in [(&u, left.clone(), right.clone()), (&-&u, -&right, -&left)] {
                    let want = cx.round(&lo);
                    let flags = cx.clear_status();
                    assert!(want.total_cmp(&cx.round(&hi)).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                    let got = cx.tan_certified_with_limit(x, p);
                    assert!(got.total_cmp(&want).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                }
            }
        }
    }
    let mut cx = Context::DEFAULT.with_rounding(Rounding::Ceiling);
    let x: Decimal = "1e-999999999999999999".parse()?;
    assert!(cx.tan_certified_with_limit(&x, 16) > x);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn crossing_a_tiny_midpoint() -> Test {
    let mut cx = Context::new(6)?;
    let near = format!("1.234564{}e-20", "9".repeat(10_000)).parse()?;
    let far: Decimal = "1.23456499999999999999999999999999999e-20".parse()?;
    for (x, expected) in [(&near, "1.23457e-20"), (&far, "1.23456e-20")] {
        let want: Decimal = expected.parse()?;
        for (argument, tangent) in [(x.clone(), want.clone()), (-x, -want)] {
            assert_eq!(cx.tan_certified(&argument), tangent);
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn minimum_stored_exponent() -> Test {
    use numkit::{MAX_EXPONENT, MAX_PRECISION};

    let stored = -MAX_EXPONENT - MAX_PRECISION as i64;
    let etiny = -MAX_EXPONENT - 15;
    for neg in [false, true] {
        for mode in MODES {
            let mut cx = Context::DEFAULT.with_rounding(mode);
            let up = mode == Rounding::Up
                || (mode == Rounding::Floor && neg)
                || (mode == Rounding::Ceiling && !neg);
            // At the smallest stored exponent, tangent lies strictly
            // between zero and half the smallest destination quantum.
            // At Etiny it is just above one quantum in magnitude.
            for (exponent, units) in [
                (stored, u128::from(up || mode == Rounding::ZeroFiveUp)),
                (etiny, 1 + u128::from(up)),
            ] {
                let x = Decimal::from_parts(neg, 1u8.into(), exponent)?;
                let y = cx.tan_certified_with_limit(&x, 16);
                assert_eq!(y.mantissa(), Some(units), "{exponent} {neg} {mode:?}");
                assert_eq!(y.exponent(), etiny);
                assert_eq!(y.is_sign_negative(), neg);
                let mut flags =
                    Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW;
                if units == 0 {
                    flags |= Status::CLAMPED;
                }
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}
