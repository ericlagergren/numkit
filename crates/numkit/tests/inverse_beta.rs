//! Inverse regularized beta tails, directed rounding and numerical limits.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
const HALF: Decimal = Decimal::new(5, 1);

#[test]
fn inverse_unit_shape_at_extreme_exponent() -> Test {
    // The quantile is p^(10^16). Directed powers at 90 digits both
    // round to the same 16-digit value.
    let p: Decimal =
        "0.48156666979899402254434830072948869883475708775222301483154296875".parse()?;
    let expected: Decimal = "4.725139422568395e-3173435791075664".parse()?;
    let mut cx = Context::new(16)?;
    assert_eq!(
        cx.beta_inv(&p, &Decimal::new(1, 16), &Decimal::ONE),
        expected
    );
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn mpmath_bisection() -> Test {
    for line in include_str!("inverse_beta.txt").lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let mut cx = Context::new(fields[0].parse()?)?;
        let p = fields[1].parse::<Decimal>()?;
        let a = fields[2].parse::<Decimal>()?;
        let b = fields[3].parse::<Decimal>()?;
        let lower = cx.regularized_beta_inv(&p, &a, &b);
        assert_eq!(
            lower,
            fields[4].parse()?,
            "lower {line}, got {lower} {:?}",
            cx.status()
        );
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        let upper = cx.regularized_beta_complement_inv(&p, &a, &b);
        assert_eq!(
            upper,
            fields[5].parse()?,
            "upper {line}, got {upper} {:?}",
            cx.status()
        );
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn exact_roots() -> Test {
    let mut cx = Context::new(20)?;
    for p in [Decimal::ZERO, -Decimal::ZERO, Decimal::ONE] {
        let x = cx.regularized_beta_inv(&p, &HALF, &Decimal::from(3));
        assert_eq!(x, p);
        assert!(!x.is_sign_negative());
        assert_eq!(
            cx.regularized_beta_complement_inv(&p, &HALF, &Decimal::from(3)),
            Decimal::ONE - &p
        );
    }
    assert_eq!(
        cx.regularized_beta_inv(&Decimal::new(6875, 4), &Decimal::from(2), &Decimal::from(3)),
        HALF
    );
    assert_eq!(
        cx.regularized_beta_complement_inv(
            &Decimal::new(3125, 4),
            &Decimal::from(2),
            &Decimal::from(3)
        ),
        HALF
    );
    assert_eq!(cx.status(), Status::EMPTY);
    let mut cx = Context::UNLIMITED;
    let p = Decimal::new(3, 1);
    assert_eq!(cx.regularized_beta_inv(&p, &Decimal::ONE, &Decimal::ONE), p);
    assert_eq!(
        cx.regularized_beta_complement_inv(&p, &Decimal::ONE, &Decimal::ONE),
        Decimal::new(7, 1)
    );
    assert_eq!(
        cx.regularized_beta_inv(&p, &HALF, &Decimal::ONE),
        Decimal::new(9, 2)
    );
    assert_eq!(
        cx.regularized_beta_complement_inv(&p, &HALF, &Decimal::ONE),
        Decimal::new(49, 2)
    );
    assert_eq!(
        cx.regularized_beta_inv(&p, &Decimal::ONE, &HALF),
        Decimal::new(51, 2)
    );
    assert_eq!(
        cx.regularized_beta_complement_inv(&p, &Decimal::ONE, &HALF),
        Decimal::new(91, 2)
    );
    assert_eq!(
        cx.regularized_beta_complement_inv(&HALF, &HALF, &HALF),
        HALF
    );
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn roundtrip() -> Test {
    let mut cx = Context::new(38)?;
    let mut check = Context::new(27)?;
    let a = Decimal::new(275, 2);
    let b = Decimal::new(35, 1);
    let mut last = Decimal::ZERO;
    let mut previous = Decimal::ONE;
    for p in [
        Decimal::new(1, 20),
        Decimal::new(1, 4),
        Decimal::new(2, 1),
        HALF,
        Decimal::new(7, 1),
        Decimal::new(9999, 4),
    ] {
        let x = cx.regularized_beta_inv(&p, &a, &b);
        let y = cx.regularized_beta_complement_inv(&p, &a, &b);
        assert!(x > last && y < previous, "p={p}, x={x}, y={y}");
        assert_eq!(check.regularized_beta(&x, &a, &b), p);
        assert_eq!(check.regularized_beta_complement(&y, &a, &b), p);
        last = x;
        previous = y;
    }
    Ok(())
}

#[test]
fn directed_tails() -> Test {
    let mut cx = Context::new(12)?;
    let a = Decimal::new(25, 1);
    let b = Decimal::new(35, 1);
    let tiny = Decimal::new(1, 1500);
    let x = cx.regularized_beta_inv(&tiny, &a, &b);
    assert!(x.is_finite() && x.adjusted() == -601, "{x}");
    assert_eq!(
        cx.regularized_beta_complement_inv(&tiny, &a, &b),
        Decimal::ONE
    );
    cx.rounding = Rounding::Floor;
    assert_eq!(
        cx.regularized_beta_complement_inv(&tiny, &a, &b),
        Decimal::new(999999999999, 12)
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut narrow = Context::new(6)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Ceiling);
    assert_eq!(
        narrow.regularized_beta_inv(&tiny, &a, &b),
        Decimal::new(1, 7)
    );
    assert!(
        narrow
            .status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT)
    );
    Ok(())
}

#[test]
fn reflection_and_symmetry() -> Test {
    let mut cx = Context::new(34)?;
    let a = Decimal::new(35, 1);
    let b = Decimal::new(275, 2);
    // Rounding this probability before inversion would erase the small tail.
    let small = Decimal::new(1, 90);
    let large = Decimal::ONE - &small;
    let x = cx.regularized_beta_inv(&small, &a, &b);
    let y = cx.regularized_beta_complement_inv(&small, &a, &b);
    assert!(x > Decimal::ZERO && y < Decimal::ONE);
    assert_eq!(cx.regularized_beta_inv(&large, &a, &b), y);
    assert_eq!(cx.regularized_beta_complement_inv(&large, &a, &b), x);

    let left = HALF - Decimal::new(1, 150);
    let mut narrow = Context::new(6)?.with_rounding(Rounding::Floor);
    assert_eq!(
        narrow.regularized_beta_inv(&left, &a, &a),
        Decimal::new(499999, 6)
    );
    narrow.rounding = Rounding::Ceiling;
    assert_eq!(
        narrow.regularized_beta_complement_inv(&left, &a, &a),
        Decimal::new(500001, 6)
    );
    Ok(())
}

#[test]
fn integer_shape_ties() -> Test {
    // I_x(2,1) = x². The quantile 0.125 is a two-digit midpoint.
    for rounding in [
        Rounding::HalfEven,
        Rounding::HalfDown,
        Rounding::HalfUp,
        Rounding::Floor,
        Rounding::Ceiling,
    ] {
        let mut cx = Context::new(2)?.with_rounding(rounding);
        let expected = cx.round(&Decimal::new(125, 3));
        cx.clear_status();
        let p = Decimal::new(15625, 6);
        let two = Decimal::from(2);
        assert_eq!(cx.regularized_beta_inv(&p, &two, &Decimal::ONE), expected);
        assert_eq!(
            cx.regularized_beta_complement_inv(&(Decimal::ONE - p), &two, &Decimal::ONE),
            expected
        );
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn domain_and_work_limits() -> Test {
    let mut cx = Context::new(16)?;
    let p = Decimal::new(1, 1);
    for invalid in [-Decimal::ONE, Decimal::INFINITY, Decimal::new(11, 1)] {
        assert!(cx.regularized_beta_inv(&invalid, &HALF, &HALF).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for invalid in [
        -Decimal::ONE,
        Decimal::ZERO,
        -Decimal::ZERO,
        Decimal::INFINITY,
    ] {
        assert!(
            cx.regularized_beta_inv(&Decimal::ZERO, &invalid, &HALF)
                .is_nan()
        );
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(
            cx.regularized_beta_complement_inv(&Decimal::ONE, &HALF, &invalid)
                .is_nan()
        );
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let signal: Decimal = "-sNaN42".parse()?;
    assert_eq!(
        cx.regularized_beta_complement_inv(&Decimal::NAN, &signal, &HALF)
            .to_string(),
        "-NaN42"
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let long = "0.".to_owned() + &"1".repeat(257);
    for (p, a, b) in [
        (long.parse()?, HALF, HALF),
        (Decimal::new(1, 1_000_001), HALF, HALF),
        (p.clone(), Decimal::new(1, 17), HALF),
        (p.clone(), HALF, Decimal::new(1, -7)),
        (p.clone(), Decimal::new(1, 16), Decimal::ONE),
        (
            p.clone(),
            Decimal::from(9_000_000),
            Decimal::from(9_000_000),
        ),
    ] {
        let value = cx.regularized_beta_inv(&p, &a, &b);
        assert!(
            value.is_finite() && value >= Decimal::ZERO && value <= Decimal::ONE,
            "{p} {a} {b}"
        );
        if b == Decimal::ONE {
            assert_eq!(
                value,
                Decimal::from_parts(false, 1u8.into(), -10_000_000_000_000_000)?
            );
            assert_eq!(cx.clear_status(), Status::EMPTY);
        } else {
            assert!(cx.clear_status().contains(Status::INEXACT));
        }
    }
    let mut wide = Context::new(129)?;
    let y = wide.regularized_beta_complement_inv(&p, &HALF, &HALF);
    assert!(y > Decimal::new(97, 2) && y < Decimal::new(98, 2));
    let mut unsupported = Context::UNLIMITED;
    unsupported.traps = Status::INSUFFICIENT_STORAGE;
    unsupported.raise(Status::OVERFLOW);
    assert_eq!(
        unsupported.checked(|c| c.regularized_beta_complement_inv(&p, &HALF, &HALF)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        unsupported.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    Ok(())
}
