//! Real hypergeometric series and exact terminating polynomials.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[cfg(target_pointer_width = "64")]
#[test]
fn excessive_precision_refuses_nonterminating_series() -> Test {
    let mut c = Context::new(Context::MAX_PRECISION - 64)?;
    assert!(c.hyp0f1(&Decimal::from(2), &Decimal::ONE).is_nan());
    assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn independent_mpmath_values() -> Test {
    let mut count = 0;
    for row in include_str!("hypergeometric.txt").lines() {
        let values: Vec<Decimal> = row
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let (reference, args) = values.split_last().unwrap();
        for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            let mut c = Context::new(42)?.with_rounding(mode);
            let mut expected = c;
            let actual = match args {
                [b, x] => c.hyp0f1(b, x),
                [a, b, x] => c.hyp1f1(a, b, x),
                [a, b, d, x] => c.hyp2f1(a, b, d, x),
                _ => unreachable!(),
            };
            assert_eq!(
                actual,
                expected.round(reference),
                "{args:?} {mode:?} {:?}",
                c.status()
            );
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
        }
        count += 1;
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn polynomial_before_a_pole_and_euler_transformation() -> Test {
    let mut c = Context::UNLIMITED;
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    let three = Decimal::from(3);
    let half = Decimal::new(5, 1);
    assert_eq!(c.hyp1f1(&(-&one), &one, &one), Decimal::ZERO);
    assert_eq!(c.hyp1f1(&(-&one), &(-&one), &two), three);
    assert_eq!(
        c.hyp2f1(&(-&two), &three, &(-&two), &two),
        Decimal::from(31)
    );
    assert_eq!(c.hyp2f1(&(-&three), &(-&one), &(-&two), &two), -two.clone());
    assert_eq!(c.hyp1f1(&Decimal::ZERO, &Decimal::ZERO, &three), one);
    // The binomial series and its differentiated form are rational.
    assert_eq!(c.hyp2f1(&one, &two, &one, &half), Decimal::from(4));
    assert_eq!(c.hyp2f1(&two, &two, &one, &half), Decimal::from(12));
    assert_eq!(c.status(), Status::EMPTY);
    // A repeating polynomial value rounds once from the exact ratio.
    let mut c = Context::new(18)?.with_rounding(Rounding::Floor);
    let mut oracle = c;
    assert_eq!(
        c.hyp1f1(&(-&three), &two, &one),
        oracle.div(&(-one), &Decimal::from(24))
    );
    assert_eq!(c.status(), oracle.status());
    Ok(())
}

#[test]
fn rational_euler_powers_and_zero_polynomial() -> Test {
    let one = Decimal::ONE;
    let half = Decimal::new(5, 1);
    let x = Decimal::new(36, 2);
    for mut c in [
        Context::UNLIMITED,
        Context::new(10)?,
        Context::new(10)?.with_rounding(Rounding::Floor),
        Context::new(10)?.with_rounding(Rounding::Ceiling),
    ] {
        // The binomial powers of 1 - x = 16/25 are exactly representable.
        assert_eq!(c.hyp2f1(&half, &one, &one, &x), Decimal::new(125, 2));
        assert_eq!(c.hyp2f1(&(-&half), &one, &one, &x), Decimal::new(8, 1));
        // The Euler polynomial 1 - 5x/2 vanishes even though sqrt(3/5)
        // is irrational.
        assert_eq!(
            c.hyp2f1(
                &Decimal::from(2),
                &Decimal::new(-15, 1),
                &one,
                &Decimal::new(4, 1)
            ),
            Decimal::ZERO
        );
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn kummer_polynomial_zeros() -> Test {
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    for mut c in [
        Context::UNLIMITED,
        Context::new(16)?.with_rounding(Rounding::Floor),
        Context::new(16)?.with_rounding(Rounding::Ceiling),
    ] {
        // exp(x) times 1+x and 1+2x/3+x²/12, respectively.
        assert_eq!(c.hyp1f1(&two, &one, &(-&one)), Decimal::ZERO);
        assert_eq!(
            c.hyp1f1(&Decimal::from(5), &Decimal::from(3), &(-&two)),
            Decimal::ZERO
        );
        assert_eq!(c.status(), Status::EMPTY);
    }
    let mut exact = Context::UNLIMITED;
    // A negative unit cannot be a root at degree u32::MAX, since
    // the degree must divide the argument raised to that power.
    let large = Decimal::from(1u64 << 32);
    assert!(exact.hyp1f1(&large, &one, &(-&one)).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    // A nonzero polynomial cannot eliminate the exponential factor.
    assert!(exact.hyp1f1(&two, &one, &one).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn poles_zero_and_nonfinite_inputs() -> Test {
    let (z, o, t) = (Decimal::ZERO, Decimal::ONE, Decimal::from(2));
    let mut c = Context::new(20)?;
    assert_eq!(c.hyp0f1(&t, &(-&z)), o);
    assert_eq!(c.hyp1f1(&o, &t, &z), o);
    assert_eq!(c.hyp2f1(&o, &t, &o, &z), o);
    assert_eq!(
        c.hyp1f1(&"-NaN7".parse::<Decimal>()?, &z, &t).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert!(c.hyp0f1(&z, &o).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.hyp1f1(&(-&t), &(-&o), &o).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.hyp2f1(&o, &o, &(-&t), &z).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.hyp0f1(&o, &Decimal::INFINITY).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.hyp2f1(&o, &"sNaN3".parse::<Decimal>()?, &t, &o).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn range_precision_and_budget() -> Test {
    let o = Decimal::ONE;
    for mut c in [Context::UNLIMITED, Context::new(129)?] {
        let y = c.hyp0f1(&o, &o);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 129);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    let mut c = Context::new(16)?;
    for x in ["1e-999999999999999999", "1e999999999999999999"] {
        assert!(c.hyp0f1(&o, &x.parse::<Decimal>()?).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    assert!(
        c.hyp1f1(&Decimal::from(-4_294_967_296_i64), &o, &o)
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.hyp2f1(&o, &o, &o, &o).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut tiny = Context::new(4)?.with_exponents(-2, 2)?;
    assert_eq!(tiny.hyp1f1(&o, &o, &Decimal::from(16)), Decimal::INFINITY);
    assert_eq!(
        tiny.clear_status(),
        Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
    );
    Ok(())
}

#[test]
fn logarithmic_identity_and_very_small_corrections() -> Test {
    let (o, t) = (Decimal::ONE, Decimal::from(2));
    let half = Decimal::new(5, 1);
    let mut c = Context::new(128)?;
    let mut wide = Context::new(154)?;
    let ln2 = wide.ln_2();
    assert_eq!(c.hyp2f1(&o, &o, &t, &half), c.mul(&ln2, &t));
    let x: Decimal = "1e-64".parse()?;
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.hyp2f1(&x, &x, &o, &x), c.next_plus(&o));
    c.rounding = Rounding::Floor;
    assert_eq!(c.hyp2f1(&x, &x, &o, &(-&x)), c.next_minus(&o));
    Ok(())
}

#[test]
fn general_tail_and_wide_inputs() -> Test {
    let o = Decimal::ONE;
    let t = Decimal::from(2);
    let x = Decimal::new(75, 2);
    let mut c = Context::new(16)?;
    // Independent mpmath values at 80 decimal digits.
    assert_eq!(
        c.hyp0f1(&o, &Decimal::new(-16001, 3)),
        "0.1715921445206073".parse::<Decimal>()?
    );
    assert_eq!(
        c.hyp1f1(&Decimal::from(100), &Decimal::from(100), &Decimal::from(17)),
        "24154952.75357530".parse::<Decimal>()?
    );
    assert_eq!(
        c.hyp1f1(&Decimal::from(-65), &o, &o),
        "-0.3100904450234702".parse::<Decimal>()?
    );
    assert_eq!(
        c.hyp2f1(&o, &o, &t, &x),
        "1.848392481493187".parse::<Decimal>()?
    );
    // Term 128 is below 5e-55, yet the sum exceeds 1e87 in magnitude.
    // Cross-checked with 6,000 decimal recurrence steps at 140 digits.
    assert_eq!(
        c.hyp2f1(&o, &t, &Decimal::new(-1705, 1), &x),
        "-9.968234900883991e87".parse::<Decimal>()?
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let wide: Decimal = format!("1.{}1", "0".repeat(70)).parse()?;
    assert_eq!(c.hyp0f1(&o, &wide), "2.279585302336067".parse::<Decimal>()?);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.hyp0f1(&o, &"1e-65".parse::<Decimal>()?), c.next_plus(&o));
    let mut exact = Context::UNLIMITED;
    assert_eq!(exact.hyp2f1(&o, &o, &o, &x), Decimal::from(4));
    assert_eq!(exact.hyp1f1(&(-&o), &wide, &wide), Decimal::ZERO);
    assert_eq!(
        exact.hyp1f1(&(-&o), &o, &Decimal::from(100)),
        Decimal::from(-99)
    );
    assert!(exact.status().is_empty());
    Ok(())
}

#[test]
fn transformations_adapt_to_work() -> Test {
    let one = Decimal::ONE;
    let half = Decimal::new(5, 1);
    // Euler reduces this to a factor times 2F1(-65,65;1/2;1/2)
    // = cos(65 π/2). The first pass at one digit has only 33 places.
    for mut c in [Context::new(1)?, Context::UNLIMITED] {
        assert_eq!(
            c.hyp2f1(&Decimal::new(655, 1), &Decimal::new(-645, 1), &half, &half),
            Decimal::ZERO
        );
        assert_eq!(c.status(), Status::EMPTY);
    }
    // (1 + 1/4)^(-400) = (4/5)^400 has exactly 362 digits.
    // At p = 362 the first pass defers the power (394 < 400).
    // The enclosure cannot exclude the exact value, so refinement
    // must revisit that transform to decide the result and flags.
    let base = Decimal::new(8, 1);
    let expected = (0..400).fold(Decimal::ONE, |v, _| &v * &base);
    let mut c = Context::new(362)?;
    assert_eq!(
        c.hyp2f1(&one, &Decimal::from(400), &one, &Decimal::new(-25, 2)),
        expected
    );
    assert_eq!(c.status(), Status::EMPTY);

    // At x close to one the original series cannot reach its tail
    // test. The transformed form (1+99x)/(1-x)^101 is still exact.
    let mut c = Context::new(16)?;
    assert_eq!(
        c.hyp2f1(
            &Decimal::from(2),
            &Decimal::from(100),
            &one,
            &Decimal::new(99999999, 8)
        ),
        "99.99999901e808".parse::<Decimal>()?
    );
    // The original series converges in a few steps. Euler would
    // otherwise expand a degree-u32::MAX polynomial or an enormous
    // power of a 20-digit fraction before trying that series.
    let tiny = Decimal::new(1, 20);
    for (a, b, expected) in [
        (Decimal::from(1u64 << 32), half, "1.000000000021475"),
        (
            Decimal::from(2),
            Decimal::from(i32::MAX - 1),
            "1.000000000042950",
        ),
    ] {
        let mut c = Context::new(16)?;
        assert_eq!(c.hyp2f1(&a, &b, &one, &tiny), expected.parse::<Decimal>()?);
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn kummer_parameter_cancellation_precedes_alignment() -> Test {
    let a = Decimal::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?;
    let x = Decimal::from_parts(false, 1u8.into(), -numkit::MAX_EXPONENT)?;
    let mut c = Context::new(8)?.with_rounding(Rounding::Ceiling);
    let above = c.next_plus(&Decimal::ONE);
    assert_eq!(c.hyp1f1(&a, &a, &x), above);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // The terminating convention has priority even if a = c.
    let m = Decimal::from(-1);
    assert_eq!(c.hyp1f1(&m, &m, &Decimal::ONE), Decimal::from(2));
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}
