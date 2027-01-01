//! Check inverse tails against independent enclosures and the forward functions.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn arb_brackets() -> Test {
    let mut count = 0;
    for row in include_str!("inverse_gamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let tail = fields.next().unwrap();
        let [a, t, lo, hi] = [(); 4].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        assert!(fields.next().is_none() && lo < hi);
        for (p, mode) in [
            (7, Rounding::Floor),
            (34, Rounding::HalfEven),
            (70, Rounding::Ceiling),
        ] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            let expected = cx.round(&lo);
            assert_eq!(expected, cx.round(&hi), "uncertain reference {row}");
            cx.clear_status();
            let got = if tail == "P" {
                cx.gamma_p_inv(&a, &t)
            } else {
                assert_eq!(tail, "Q");
                cx.gamma_q_inv(&a, &t)
            };
            assert_eq!(got, expected, "{tail}({a}, x) = {t} at {p} digits");
            assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
            count += 1;
        }
    }
    assert_eq!(count, 78);
    Ok(())
}

#[test]
fn monotonicity_and_round_trip() -> Test {
    let mut cx = Context::new(34)?;
    let mut check = Context::new(20)?;
    for a in [Decimal::new(25, 2), Decimal::new(25, 1), Decimal::from(20)] {
        let mut last_p = Decimal::ZERO;
        let mut last_q = Decimal::INFINITY;
        for i in [1, 9, 49, 50, 51, 91, 99] {
            let t = Decimal::new(i, 2);
            let lower = cx.gamma_p_inv(&a, &t);
            let upper = cx.gamma_q_inv(&a, &t);
            assert!(last_p < lower && upper < last_q, "a={a} t={t}");
            assert_eq!(check.gamma_p(&a, &lower), t);
            assert_eq!(check.gamma_q(&a, &upper), t);
            last_p = lower;
            last_q = upper;
        }
    }
    Ok(())
}

#[test]
fn complement_before_rounding_and_directed_tiny_results() -> Test {
    let tiny = Decimal::new(1, 1000);
    let near_one = format!("0.{}", "9".repeat(1000)).parse::<Decimal>()?;
    let mut cx = Context::new(16)?;
    let a = Decimal::new(5, 1);
    assert_eq!(cx.gamma_p_inv(&a, &near_one), cx.gamma_q_inv(&a, &tiny));
    assert_eq!(cx.gamma_q_inv(&a, &near_one), cx.gamma_p_inv(&a, &tiny));
    cx.rounding = Rounding::Floor;
    assert_eq!(cx.gamma_p_inv(&Decimal::ONE, &tiny), tiny);
    let t = Decimal::new(5, 201);
    assert_eq!(cx.gamma_p_inv(&Decimal::from(2), &t), Decimal::new(1, 100));
    cx.rounding = Rounding::Ceiling;
    assert_eq!(
        cx.gamma_p_inv(&Decimal::from(2), &t),
        "1.000000000000001e-100".parse()?
    );
    assert_eq!(
        cx.gamma_p_inv(&Decimal::ONE, &tiny),
        "1.000000000000001e-1000".parse()?
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn endpoints_nan_and_invalid_domains() -> Test {
    let mut cx = Context::UNLIMITED;
    let a = Decimal::from(1_000_001);
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(cx.gamma_p_inv(&a, &zero), Decimal::ZERO);
        assert_eq!(cx.gamma_q_inv(&a, &Decimal::ONE), Decimal::ZERO);
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(cx.gamma_p_inv(&a, &Decimal::ONE), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        assert_eq!(cx.gamma_q_inv(&a, &zero), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    for a in [
        Decimal::ZERO,
        -Decimal::ONE,
        Decimal::INFINITY,
        -Decimal::INFINITY,
    ] {
        assert!(cx.gamma_p_inv(&a, &Decimal::ZERO).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.gamma_q_inv(&a, &Decimal::ONE).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for t in [
        -Decimal::ONE,
        Decimal::from(2),
        Decimal::INFINITY,
        -Decimal::INFINITY,
    ] {
        assert!(cx.gamma_p_inv(&Decimal::ONE, &t).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.gamma_q_inv(&Decimal::ONE, &t).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let quiet = "NaN12".parse::<Decimal>()?;
    let signaling = "-sNaN7".parse::<Decimal>()?;
    assert_eq!(cx.gamma_p_inv(&quiet, &Decimal::ZERO).to_string(), "NaN12");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    assert_eq!(cx.gamma_q_inv(&quiet, &signaling).to_string(), "-NaN7");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn budgets_range_and_traps() -> Test {
    let half = Decimal::new(5, 1);
    let mut exact = Context::UNLIMITED;
    assert!(exact.gamma_p_inv(&Decimal::ONE, &half).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut wide = Context::new(513)?;
    assert_eq!(wide.gamma_p_inv(&Decimal::ONE, &half), wide.ln_2());
    assert_eq!(wide.gamma_q_inv(&Decimal::ONE, &half), wide.ln_2());
    let mut c = Context::DEFAULT;
    let median = c.gamma_p_inv(&Decimal::from(1_000_001), &half);
    assert!(median > Decimal::from(1_000_000) && median < Decimal::from(1_000_001));
    c.clear_status();
    assert_eq!(c.gamma_q_inv(&Decimal::new(1, 513), &half), Decimal::ZERO);
    assert!(c.status().contains(Status::UNDERFLOW));
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let z = cx.gamma_p_inv(&half, &-Decimal::ZERO);
    assert!(z.is_zero() && !z.is_sign_negative());
    assert_eq!(z.exponent(), -2);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let tiny = Decimal::new(1, 100);
    cx.traps = Status::UNDERFLOW;
    assert_eq!(
        cx.checked(|c| c.gamma_p_inv(&half, &tiny)),
        Err(Status::UNDERFLOW)
    );
    assert!(
        cx.clear_status()
            .contains(Status::INEXACT | Status::SUBNORMAL)
    );
    cx.traps = Status::OVERFLOW;
    assert_eq!(
        cx.checked(|c| c.gamma_q_inv(&half, &tiny)),
        Err(Status::OVERFLOW)
    );
    Ok(())
}

#[test]
fn fixed_point_proposal_rejects_unavailable_storage() -> Test {
    let large = "1e999999999999999999".parse::<Decimal>()?;
    let small = "1e-10000000000000000".parse::<Decimal>()?;
    let half = Decimal::new(5, 1);
    let mut cx = Context::new(8)?.with_traps(Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::CLAMPED);
    for (shape, p, lower) in [
        (&large, &half, true),
        (&large, &half, false),
        (&small, &small, false),
    ] {
        let answer = cx.checked(|c| {
            if lower {
                c.gamma_p_inv(shape, p)
            } else {
                c.gamma_q_inv(shape, p)
            }
        });
        assert_eq!(answer, Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(cx.status(), Status::CLAMPED | Status::INSUFFICIENT_STORAGE);
    }

    // A larger target still has a proved tiny result and needs no
    // fixed-point expansion.
    cx.clear_status();
    assert_eq!(
        cx.checked(|c| c.gamma_q_inv(&small, &half)),
        Ok(Decimal::ZERO)
    );
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn exact_leading_term_beyond_four_guard_digits() -> Test {
    let t: Decimal = "76207882639842e-20000000000000".parse()?;
    let shape = Decimal::from(2);
    for (mode, expected) in [
        (Rounding::Floor, "12345678e-10000000000000"),
        (Rounding::Ceiling, "12345679e-10000000000000"),
    ] {
        let mut cx = Context::new(8)?.with_rounding(mode);
        let expected: Decimal = expected.parse()?;
        cx.raise(Status::CLAMPED);
        assert!(cx.gamma_p_inv(&shape, &t).total_cmp(&expected).is_eq());
        assert_eq!(
            cx.status(),
            Status::CLAMPED | Status::INEXACT | Status::ROUNDED
        );
    }
    Ok(())
}
