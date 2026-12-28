//! Directed MPFR witnesses, sign symmetry and integer neighbors.

use numkit::{Context, Decimal, Rounding, Status};

use super::{MODES, Test, reference};

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("../certified_sinc.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let x: Decimal = fields.next().ok_or("missing input")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (expected, flags) = reference(fields.next().ok_or("missing result")?)?;
            for value in [x.clone(), -x.clone()] {
                let got = cx.sinc_pi_certified_with_limit(&value, 512);
                assert_eq!(got.to_string(), expected, "{value} {mode:?}");
                assert_eq!(cx.clear_status(), flags, "{value} {mode:?}");
                count += 1;
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 700);
    Ok(())
}

/// Compare with a short witness in the same open rounding cell. Include
/// signed arguments and the normal, subnormal and underflow boundaries.
fn witness(input: &str, proxy: &str, budget: usize) -> Test {
    let x: Decimal = input.parse()?;
    let reference: Decimal = proxy.parse()?;
    for emin in [-20001, -20000, -10000, -9999, -9998, -9997, -50, 0] {
        for mode in MODES {
            let mut cx = Context::new(3)?
                .with_exponents(emin, 2)?
                .with_rounding(mode);
            let expected = cx.round(&reference);
            let flags = cx.clear_status();
            for value in [x.clone(), -x.clone()] {
                let got = cx.sinc_pi_certified_with_limit(&value, budget);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "{mode:?} {emin} {got} vs {expected}"
                );
                assert_eq!(cx.clear_status(), flags, "{mode:?} {emin}");
            }
        }
    }
    Ok(())
}

#[test]
fn signed_integer_neighbors_and_ties() -> Test {
    let zeros = "0".repeat(9_999);
    let nines = "9".repeat(9_999);
    // The ratio 1.245·10^−10000 is exactly a 3-digit midpoint.
    // With k = 1 the denominator determines the side of this cut.
    witness(&format!("1.{zeros}1245000"), "-1.244999999e-10000", 5)?;
    witness(&format!("0.{nines}8755000"), "1.245000001e-10000", 5)?;
    // The absolute ratio is exactly 10^−10000. Exercise carry to
    // normal and zero-five-up on either side of that boundary.
    witness(&format!("2.{zeros}2000"), "9.999999999e-10001", 5)?;
    witness(&format!("1.{nines}8000"), "-1.000000001e-10000", 5)?;
    // 1/3 does not terminate. Keep both numerator and denominator
    // bounds on their own grids instead of using an exact ratio.
    witness(&format!("3.{zeros}1"), "-3.333333333e-10001", 48)?;
    witness(&format!("2.{nines}9"), "3.333333333e-10001", 48)?;
    Ok(())
}

#[test]
fn quadratic_correction_dominates_on_both_sides() -> Test {
    // k = 10^10000, |d| = 10^−10000, so k|d| = 1. Here the
    // magnitude is below |d|/k even on the left of the integer.
    let zeros = "0".repeat(9_999);
    let nines = "9".repeat(10_000);
    witness(&format!("1{zeros}0.{zeros}100"), "9.999999999e-20001", 5)?;
    witness(&format!("{nines}.{nines}00"), "-9.999999999e-20001", 5)?;
    Ok(())
}

#[test]
fn ambiguous_comparison_refines() -> Test {
    // k = 10^50, d = −10^−51. The exponent-only comparison cannot
    // separate k|d| from 1/10. The true magnitude is just above
    // 10^−101 because 2d² < |d|/k.
    let nines = "9".repeat(50);
    let input = format!("{nines}.{nines}9");
    let x: Decimal = input.parse()?;
    let mut cx = Context::new(3)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|work| work.sinc_pi_certified_with_limit(&x, 36)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::INSUFFICIENT_STORAGE | Status::OVERFLOW
    );
    witness(&input, "-1.00000001e-101", 256)?;
    Ok(())
}

#[test]
fn exact_and_special() -> Test {
    let mut cx = Context::UNLIMITED;
    for text in ["0", "-0.00", "0e999999999999999999"] {
        assert!(
            cx.sinc_pi_certified_with_limit(&text.parse()?, 0)
                .total_cmp(&Decimal::ONE)
                .is_eq()
        );
    }
    for text in ["1", "-3.0", "1e999999999999999999"] {
        assert!(
            cx.sinc_pi_certified_with_limit(&text.parse()?, 0)
                .total_cmp(&Decimal::ZERO)
                .is_eq()
        );
    }
    assert_eq!(
        cx.sinc_pi_certified(&"-NaN27".parse()?).to_string(),
        "-NaN27"
    );
    assert_eq!(cx.status(), Status::EMPTY);
    for x in [Decimal::INFINITY, -Decimal::INFINITY, Decimal::SNAN] {
        assert!(cx.sinc_pi_certified_with_limit(&x, 0).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let half = Decimal::new(5, 1);
    assert!(cx.sinc_pi_certified(&half).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut finite = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    assert!(finite.sinc_pi_certified_with_limit(&half, 3).is_nan());
    assert_eq!(finite.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        finite.sinc_pi_certified(&-Decimal::ZERO).to_string(),
        "1.00"
    );
    assert_eq!(finite.clear_status(), Status::CLAMPED);
    assert_eq!(finite.sinc_pi_certified(&-Decimal::ONE).to_string(), "0.00");
    assert_eq!(finite.clear_status(), Status::CLAMPED);
    witness("1e-1000000000009999999", "0.99999999999", 3)?;
    Ok(())
}
