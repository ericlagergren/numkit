//! Regularized incomplete beta tails, exact cases and guarded references.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
const HALF: Decimal = Decimal::new(5, 1);

#[test]
fn exact_unit_shape_with_a_compact_extreme_power() -> Test {
    let x = Decimal::new(1, 200_000_000);
    let expected = Decimal::new(1, 400_000_000);
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        cx.regularized_beta(&x, &Decimal::from(2), &Decimal::ONE),
        expected
    );
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(
        cx.regularized_beta(&x, &HALF, &Decimal::ONE),
        Decimal::new(1, 100_000_000)
    );
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(
        cx.regularized_beta(&Decimal::new(1, 200_000_001), &HALF, &Decimal::ONE)
            .is_nan()
    );
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut rounded = Context::new(6)?.with_rounding(Rounding::Floor);
    assert_eq!(
        rounded.regularized_beta_complement(&x, &Decimal::from(2), &Decimal::ONE),
        Decimal::new(999999, 6)
    );
    assert_eq!(rounded.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn mpmath_references() -> Test {
    for line in include_str!("decimal_beta.txt").lines() {
        let mut words = line.split_whitespace();
        let mut cx = Context::new(words.next().unwrap().parse()?)?;
        let x: Decimal = words.next().unwrap().parse()?;
        let a: Decimal = words.next().unwrap().parse()?;
        let b: Decimal = words.next().unwrap().parse()?;
        let lower: Decimal = words.next().unwrap().parse()?;
        let upper: Decimal = words.next().unwrap().parse()?;
        assert_eq!(
            cx.regularized_beta(&x, &a, &b),
            lower,
            "{line} {:?}",
            cx.status()
        );
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(
            cx.regularized_beta_complement(&x, &a, &b),
            upper,
            "{line} {:?}",
            cx.status()
        );
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn normalization_with_a_shape_sum_wider_than_working_precision() -> Test {
    let x = Decimal::new(25, 2);
    let reflected = Decimal::new(75, 2);
    let tiny = Decimal::new(1, 60);
    // mpmath at 120 digits. The shapes make a+b inexact in the first
    // pass, on both sides of the log-gamma recurrence threshold at two.
    for (shape, expected) in [
        (
            Decimal::new(75, 2),
            "5.31787756698311368330289471711597e-61",
        ),
        (
            Decimal::new(8125, 3),
            "2.03334651175622905007639074198802e-66",
        ),
    ] {
        let expected: Decimal = expected.parse()?;
        for mode in [Rounding::Floor, Rounding::Ceiling] {
            let mut cx = Context::new(12)?.with_rounding(mode);
            let tail = cx.round(&expected);
            cx.clear_status();
            assert_eq!(cx.regularized_beta(&x, &shape, &tiny), tail);
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(
                cx.regularized_beta_complement(&reflected, &tiny, &shape),
                tail
            );
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn exact_cases() -> Test {
    let mut cx = Context::UNLIMITED;
    for (x, a, b, lower, upper) in [
        (
            -Decimal::ZERO,
            HALF,
            Decimal::ONE,
            Decimal::ZERO,
            Decimal::ONE,
        ),
        (Decimal::ONE, HALF, HALF, Decimal::ONE, Decimal::ZERO),
        (HALF, HALF, HALF, HALF, HALF),
        (
            Decimal::new(25, 2),
            Decimal::ONE,
            Decimal::ONE,
            Decimal::new(25, 2),
            Decimal::new(75, 2),
        ),
        (
            HALF,
            Decimal::from(2),
            Decimal::from(3),
            Decimal::new(6875, 4),
            Decimal::new(3125, 4),
        ),
    ] {
        let p = cx.regularized_beta(&x, &a, &b);
        let q = cx.regularized_beta_complement(&x, &a, &b);
        assert_eq!(p, lower);
        assert_eq!(q, upper);
        assert!(!p.is_sign_negative() && !q.is_sign_negative());
        assert_eq!(cx.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn directed_square() -> Test {
    let mut cx = Context::new(6)?.with_rounding(Rounding::Floor);
    let x = Decimal::new(25, 2);
    let y = cx.regularized_beta(&x, &HALF, &Decimal::ONE);
    let z = cx.regularized_beta_complement(&x, &HALF, &Decimal::ONE);
    assert_eq!((y, z), (HALF, HALF));
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn exact_fourth_root_and_reflection() -> Test {
    let (x, rest) = (Decimal::new(625, 4), Decimal::new(9375, 4));
    let shape = Decimal::new(25, 2);
    for mut cx in [Context::UNLIMITED, Context::new(6)?] {
        for (b, lower, upper) in [
            (Decimal::ONE, HALF, HALF),
            (
                Decimal::from(2),
                Decimal::new(6171875, 7),
                Decimal::new(3828125, 7),
            ),
        ] {
            let mut oracle = cx;
            let p = oracle.round(&lower);
            let q = oracle.round(&upper);
            for (t, a, b, p, q) in [(&x, &shape, &b, &p, &q), (&rest, &b, &shape, &q, &p)] {
                assert_eq!(cx.regularized_beta(t, a, b), *p);
                assert_eq!(cx.regularized_beta_complement(t, a, b), *q);
                assert_eq!(cx.clear_status(), oracle.status());
            }
        }
    }
    Ok(())
}

#[test]
fn mirrored_squares_and_ties() -> Test {
    let (x, y) = (Decimal::new(9, 2), Decimal::new(91, 2));
    let (a, b) = (Decimal::ONE, HALF);
    for r in [Rounding::Floor, Rounding::Ceiling] {
        let mut cx = Context::new(4)?.with_rounding(r);
        assert_eq!(cx.regularized_beta(&x, &b, &a), Decimal::new(3, 1));
        assert_eq!(
            cx.regularized_beta_complement(&x, &b, &a),
            Decimal::new(7, 1)
        );
        assert_eq!(cx.regularized_beta(&y, &a, &b), Decimal::new(7, 1));
        assert_eq!(
            cx.regularized_beta_complement(&y, &a, &b),
            Decimal::new(3, 1)
        );
        assert_eq!(cx.status(), Status::EMPTY);
    }
    for r in [Rounding::HalfEven, Rounding::HalfDown, Rounding::HalfUp] {
        let mut cx = Context::new(2)?.with_rounding(r);
        // I_0.5(3,1) = 0.125, exactly between 0.12 and 0.13.
        let expected = cx.round(&Decimal::new(125, 3));
        cx.clear_status();
        assert_eq!(cx.regularized_beta(&HALF, &Decimal::from(3), &a), expected);
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn tiny_tail_and_directed_rounding() -> Test {
    let a = Decimal::new(35, 1);
    let b = Decimal::new(275, 2);
    let x: Decimal = "0.9999999999999999999999999999999999999999".parse()?;
    let mut cx = Context::new(6)?.with_rounding(Rounding::Floor);
    assert_eq!(cx.regularized_beta(&x, &a, &b), Decimal::new(999999, 6));
    assert_eq!(
        cx.regularized_beta_complement(&x, &a, &b),
        Decimal::new(125763, 114)
    );
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.regularized_beta(&x, &a, &b), Decimal::ONE);
    assert_eq!(
        cx.regularized_beta_complement(&x, &a, &b),
        Decimal::new(125764, 114)
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);

    let mut narrow = cx.with_exponents(-2, 2)?;
    assert_eq!(
        narrow.regularized_beta_complement(&x, &a, &b),
        Decimal::new(1, 7)
    );
    assert_eq!(
        narrow.clear_status(),
        Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED
    );
    narrow.rounding = Rounding::HalfEven;
    assert_eq!(
        narrow.regularized_beta_complement(&x, &a, &b),
        Decimal::ZERO
    );
    assert!(
        narrow
            .status()
            .contains(Status::UNDERFLOW | Status::CLAMPED)
    );
    Ok(())
}

#[test]
fn domain_and_exhaustion() -> Test {
    let mut cx = Context::new(12)?;
    for x in [-Decimal::ONE, Decimal::new(11, 1), Decimal::INFINITY] {
        assert!(cx.regularized_beta(&x, &HALF, &HALF).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for shape in [
        Decimal::ZERO,
        -Decimal::ZERO,
        -Decimal::ONE,
        Decimal::INFINITY,
    ] {
        assert!(cx.regularized_beta(&Decimal::ZERO, &HALF, &shape).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(
            cx.regularized_beta_complement(&Decimal::ONE, &shape, &HALF)
                .is_nan()
        );
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let signal: Decimal = "-sNaN7".parse()?;
    assert_eq!(
        cx.regularized_beta(&Decimal::NAN, &signal, &HALF)
            .to_string(),
        "-NaN7"
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let mut large = Context::new(129)?;
    large.traps = Status::INSUFFICIENT_STORAGE;
    large.raise(Status::OVERFLOW);
    let y = large
        .checked(|c| c.regularized_beta(&HALF, &HALF, &Decimal::ONE))
        .map_err(|_| "wide beta")?;
    assert_eq!(y, large.sqrt(&HALF));
    assert_eq!(
        large.status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    let mut exact = Context::UNLIMITED;
    assert!(exact.regularized_beta(&HALF, &HALF, &Decimal::ONE).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    for shape in [Decimal::new(1, -7), Decimal::new(1, 17)] {
        let y = cx.regularized_beta(&HALF, &shape, &HALF);
        assert!(y > Decimal::ZERO && y <= Decimal::ONE);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let tiny = cx.regularized_beta(&Decimal::new(1, 1_000_001), &HALF, &HALF);
    assert_eq!(tiny.adjusted(), -500001);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn large_central_shapes() -> Test {
    let shape = Decimal::from(9_000_000);
    let x = Decimal::new(4_999_999_999, 10);
    let mut cx = Context::new(16)?;
    let lower = cx.regularized_beta(&x, &shape, &shape);
    assert!(lower > Decimal::new(49999, 5) && lower < HALF);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
