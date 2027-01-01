//! Real higher derivatives of the digamma function.
#![cfg(feature = "stats")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn independent_mpmath_values() -> Test {
    let mut count = 0;
    for row in include_str!("polygamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let n = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let reference: Decimal = fields.next().unwrap().parse()?;
        for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            let mut c = Context::new(36)?.with_rounding(mode);
            let mut expected = c;
            assert_eq!(
                c.polygamma(n, &x),
                expected.round(&reference),
                "{n} {x} {mode:?} {:?}",
                c.status()
            );
            assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
        }
        count += 1;
    }
    assert_eq!(count, 19);
    Ok(())
}

#[test]
fn recurrence_and_maximum_precision() -> Test {
    let mut w = Context::new(128)?;
    let mut c = Context::new(118)?;
    let x = Decimal::new(225, 2);
    let next = w.add(&x, &Decimal::ONE);
    for n in [1, 2, 8, 32] {
        let a = w.polygamma(n, &x);
        let b = w.polygamma(n, &next);
        let difference = c.sub(&a, &b);
        let f = Decimal::from(numkit::discrete::factorial(n)?);
        let f = if n % 2 == 0 { -f } else { f };
        let denominator = w.powi(&x, n as i32 + 1);
        assert_eq!(difference, c.div(&f, &denominator), "order {n}");
    }
    let mut w = Context::new(140)?;
    let mut c = Context::new(128)?;
    let pi = w.pi();
    let square = w.mul(&pi, &pi);
    assert_eq!(c.trigamma(&Decimal::ONE), c.div(&square, &Decimal::from(6)));
    Ok(())
}

#[test]
fn orders_poles_and_limits() -> Test {
    let mut c = Context::new(15)?;
    let x = Decimal::new(-5, 1);
    assert_eq!(c.polygamma(0, &x), c.digamma(&x));
    c.clear_status();
    for n in [1, 2, 31, 32] {
        for zero in [Decimal::ZERO, -Decimal::ZERO] {
            let pole = c.polygamma(n, &zero);
            assert!(pole.is_infinite());
            assert_eq!(pole.is_sign_negative(), n % 2 == 0);
            assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        }
        let z = c.polygamma(n, &Decimal::INFINITY);
        assert!(z.is_zero());
        assert_eq!(z.is_sign_negative(), n % 2 == 0);
        assert_eq!(c.status(), Status::EMPTY);
        for negative in [&x, &Decimal::NEG_INFINITY] {
            assert!(c.polygamma(n, negative).is_nan());
            assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        }
    }
    assert_eq!(
        c.trigamma(&"-NaN6".parse::<Decimal>()?).to_string(),
        "-NaN6"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.polygamma(2, &"sNaN5".parse::<Decimal>()?).to_string(),
        "NaN5"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for mut c in [Context::new(129)?, Context::UNLIMITED] {
        let y = c.trigamma(&Decimal::ONE);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 129);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    for n in [33, u32::MAX] {
        assert!(c.polygamma(n, &Decimal::ONE).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn one_sided_corrections_and_exponent_extremes() -> Test {
    let mut c = Context::new(16)?.with_rounding(Rounding::Ceiling);
    for (s, leading) in [("1e-5000", "1e10000"), ("1e5000", "1e-5000")] {
        let x: Decimal = s.parse()?;
        let leading: Decimal = leading.parse()?;
        assert_eq!(c.trigamma(&x), c.next_plus(&leading));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    c.rounding = Rounding::Floor;
    let x: Decimal = "1e-5000".parse()?;
    let leading: Decimal = "-2e15000".parse()?;
    assert_eq!(c.polygamma(2, &x), c.next_minus(&leading));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    assert_eq!(c.trigamma(&huge), tiny);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    assert_eq!(c.polygamma(32, &tiny), Decimal::NEG_INFINITY);
    assert_eq!(
        c.clear_status(),
        Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
    );
    assert_eq!(c.polygamma(32, &huge), c.next_minus(&Decimal::ZERO));
    assert!(c.status().contains(Status::UNDERFLOW | Status::SUBNORMAL));
    Ok(())
}

#[test]
fn all_rounding_modes_at_the_order_limit() -> Test {
    let reference: Decimal = include_str!("polygamma.txt")
        .lines()
        .find_map(|line| line.strip_prefix("32 127.5 "))
        .unwrap()
        .parse()?;
    let x = Decimal::new(1275, 1);
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Up,
        Rounding::Down,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ] {
        for p in [1, 24] {
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut expected = c;
            assert_eq!(
                c.polygamma(32, &x),
                expected.round(&reference),
                "{mode:?} at {p}"
            );
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(c.rounding, mode);
        }
    }
    Ok(())
}
