//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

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

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("decimal_agm.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().unwrap().parse()?;
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let y: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields.next().unwrap().split_once(':').unwrap();
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            let got = cx.arithmetic_geometric_mean(&x, &y);
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{x} {y} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{x} {y} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 340);
    Ok(())
}

#[test]
fn exact_domains_and_symmetry() -> Test {
    let mut cx = Context::new(8)?;
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        for y in [-Decimal::ZERO, Decimal::ONE] {
            let z = cx.arithmetic_geometric_mean_with_limit(&x, &y, 0);
            assert!(z.is_zero() && !z.is_sign_negative());
        }
    }
    let finer = Decimal::new(100, 2);
    for (x, y) in [(&Decimal::ONE, &finer), (&finer, &Decimal::ONE)] {
        let z = cx.arithmetic_geometric_mean_with_limit(x, y, 0);
        assert_eq!(z.to_string(), "1.00");
    }
    assert_eq!(cx.status(), Status::EMPTY);
    for x in [-Decimal::ONE, Decimal::INFINITY] {
        assert!(cx.arithmetic_geometric_mean(&x, &Decimal::ZERO).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let snan: Decimal = "-sNaN45".parse()?;
    assert_eq!(
        cx.arithmetic_geometric_mean(&Decimal::NAN, &snan)
            .to_string(),
        "-NaN45"
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let x = Decimal::new(1234567, 12);
    let y = Decimal::new(789, 1);
    let a = cx.arithmetic_geometric_mean(&x, &y);
    assert_eq!(a, cx.arithmetic_geometric_mean(&y, &x));
    assert!(cx.geometric_mean(&x, &y) < a && a < cx.mean(&[x, y])?);
    Ok(())
}

#[test]
fn large_scales_and_gaps() -> Test {
    let mut cx = Context::new(6)?;
    for scale in ["999999999999999999", "-999999999999999999"] {
        let x: Decimal = format!("1E{scale}").parse()?;
        let y: Decimal = format!("2E{scale}").parse()?;
        let z = cx.arithmetic_geometric_mean(&x, &y);
        assert_eq!(z, format!("1.45679E{scale}").parse()?);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let far = Decimal::new(1, -1_000_000_000);
    assert!(cx.arithmetic_geometric_mean(&Decimal::ONE, &far).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut exact = Context::UNLIMITED;
    assert_eq!(exact.arithmetic_geometric_mean(&far, &far), far);
    assert!(
        exact
            .arithmetic_geometric_mean(&Decimal::ONE, &Decimal::from(2))
            .is_nan()
    );
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn near_midpoint_requires_refinement() -> Test {
    let mut cx = Context::new(3)?;
    cx.raise(Status::OVERFLOW);
    cx.traps = Status::INSUFFICIENT_STORAGE | Status::INEXACT;
    let x = Decimal::new(1245, 3);
    let y: Decimal = "1.245000000000000000000000000000000001".parse()?;
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.arithmetic_geometric_mean_with_limit(&x, &y, 24)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(
        cx.arithmetic_geometric_mean_with_limit(&x, &y, 70),
        Decimal::new(125, 2)
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
