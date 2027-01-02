//! Real integer-order Bessel functions, including cancellation at zeros of J.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn mpmath_and_cancellation() -> Test {
    let mut count = 0;
    for row in include_str!("bessel.txt").lines() {
        let mut fields = row.split_whitespace();
        let n = fields.next().unwrap().parse()?;
        let [x, j, i] = [(); 3].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        for mode in MODES {
            let mut cx = Context::new(48)?.with_rounding(mode);
            let mut expected = cx;
            assert_eq!(
                cx.bessel_j(n, &x),
                expected.round(&j),
                "J {n} {x} {mode:?} {:?}",
                cx.status()
            );
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(
                cx.bessel_i(n, &x),
                expected.round(&i),
                "I {n} {x} {mode:?} {:?}",
                cx.status()
            );
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        count += 1;
    }
    assert_eq!(count, 23);
    Ok(())
}

#[test]
fn limiting_values_and_parity() {
    let mut c = Context::UNLIMITED;
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.bessel_i(0, &zero), Decimal::ONE);
        assert_eq!(c.bessel_j(0, &zero), Decimal::ONE);
        assert_eq!(c.bessel_j(i32::MIN, &zero), Decimal::ZERO);
        for n in [-3, -2, 1, 4] {
            let j = c.bessel_j(n, &zero);
            let i = c.bessel_i(n, &zero);
            assert!(j.is_zero() && i.is_zero());
            assert_eq!(
                j.is_sign_negative(),
                n % 2 != 0 && (zero.is_sign_negative() != (n < 0))
            );
            assert_eq!(i.is_sign_negative(), n % 2 != 0 && zero.is_sign_negative());
        }
    }
    assert_eq!(c.bessel_j(2, &Decimal::INFINITY), Decimal::ZERO);
    assert!(c.bessel_j(1, &Decimal::NEG_INFINITY).is_sign_negative());
    assert_eq!(
        c.bessel_i(-3, &Decimal::NEG_INFINITY),
        Decimal::NEG_INFINITY
    );
    assert_eq!(c.bessel_i(-2, &Decimal::NEG_INFINITY), Decimal::INFINITY);
    assert_eq!(c.status(), Status::EMPTY);
}

#[test]
fn recurrence_at_maximum_precision() -> Test {
    let mut w = Context::new(512)?;
    let mut c = Context::new(503)?;
    let x = Decimal::from(64);
    // The three-term recurrences simplify at x = 2n.
    let a = w.bessel_j(31, &x);
    let b = w.bessel_j(33, &x);
    assert_eq!(c.add(&a, &b), c.bessel_j(32, &x));
    let a = w.bessel_i(31, &x);
    let b = w.bessel_i(33, &x);
    assert_eq!(c.sub(&a, &b), c.bessel_i(32, &x));
    Ok(())
}

#[test]
fn one_sided_tiny_corrections_and_range() -> Test {
    let mut c = Context::new(8)?.with_rounding(Rounding::Floor);
    let x: Decimal = "1e-5000".parse()?;
    let leading: Decimal = "5e-5001".parse()?;
    assert_eq!(c.bessel_j(0, &x), c.next_minus(&Decimal::ONE));
    assert_eq!(c.bessel_i(0, &x), Decimal::ONE);
    assert_eq!(c.bessel_j(1, &x), c.next_minus(&leading));
    assert_eq!(c.bessel_i(1, &x), leading);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.bessel_i(0, &x), c.next_plus(&Decimal::ONE));
    assert_eq!(c.bessel_i(1, &x), c.next_plus(&leading));
    assert_eq!(c.bessel_j(1, &(-x)), c.next_plus(&(-leading)));

    let tiny: Decimal = "-1e-999999999999999999".parse()?;
    c.rounding = Rounding::Floor;
    let under = c.bessel_i(255, &tiny);
    assert!(under < Decimal::ZERO && under == c.next_minus(&Decimal::ZERO));
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    let mut narrow = Context::new(5)?.with_exponents(-2, 2)?;
    assert_eq!(
        narrow.bessel_i(1, &Decimal::from(-64)),
        Decimal::NEG_INFINITY
    );
    assert!(
        narrow
            .clear_status()
            .contains(Status::OVERFLOW | Status::INEXACT)
    );
    Ok(())
}

#[test]
fn budgets_and_nan_propagation() -> Test {
    let mut c = Context::DEFAULT;
    for (n, x) in [(0, 929), (-3, -929), (1_539_949, 1), (i32::MIN, 2)] {
        assert!(c.bessel_i(n, &Decimal::from(x)).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for (n, x) in [(1_539_949, 1), (i32::MIN, 2), (-257, -70000)] {
        assert!(c.bessel_j(n, &Decimal::from(x)).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    // The 1,100th place determines whether J₁(x) falls above or
    // below a rounding boundary. Do not guess at the work limit.
    let hard: Decimal = format!("2.{}1e-5000", "0".repeat(1099)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(c.bessel_j(1, &hard), Decimal::new(1, 5000));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    for mut c in [Context::UNLIMITED, Context::new(513)?] {
        let y = c.bessel_i(1, &Decimal::ONE);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 513);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        assert_eq!(c.bessel_j(0, &Decimal::ZERO), Decimal::ONE);
        assert_eq!(
            c.bessel_j(1, &"-NaN7".parse::<Decimal>()?).to_string(),
            "-NaN7"
        );
        assert_eq!(
            c.bessel_i(2, &"sNaN4".parse::<Decimal>()?).to_string(),
            "NaN4"
        );
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}
