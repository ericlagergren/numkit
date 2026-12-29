//! Independent Arb intervals for real Airy functions and cancellation checks.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};
type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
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
];

#[test]
fn independent_arb_intervals() -> Test {
    let mut count = 0;
    for row in include_str!("airy.txt").lines() {
        let mut fields = row.split_whitespace();
        let [x, al, ah, bl, bh] =
            [(); 5].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        for mode in MODES {
            let mut c = Context::new(50)?.with_rounding(mode);
            let mut oracle = c;
            let a = oracle.round(&al);
            let b = oracle.round(&bl);
            assert_eq!(a, oracle.round(&ah));
            assert_eq!(b, oracle.round(&bh));
            assert_eq!(c.airy_ai(&x), a, "Ai {x} {mode:?} {:?}", c.status());
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(c.airy_bi(&x), b, "Bi {x} {mode:?} {:?}", c.status());
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        count += 1;
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn high_precision_and_near_zero() -> Test {
    let row = include_str!("airy.txt")
        .lines()
        .find(|line| line.starts_with("32 "))
        .unwrap();
    let mut fields = row.split_whitespace();
    let [x, al, ah, bl, bh] = [(); 5].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
    let mut c = Context::new(512)?;
    let a = c.airy_ai(&x);
    let b = c.airy_bi(&x);
    for bound in [al, ah] {
        assert_eq!(a, c.round(&bound));
    }
    for bound in [bl, bh] {
        assert_eq!(b, c.round(&bound));
    }
    let hard: Decimal = include_str!("airy_root.txt").trim().parse()?;
    let mut c = Context::new(16)?;
    assert_eq!(
        c.airy_ai(&hard),
        "-3.895484365135843e-1101".parse::<Decimal>()?
    );
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn initial_conditions_and_extreme_tiny_arguments() -> Test {
    let mut w = Context::new(144)?;
    let mut c = Context::new(126)?;
    let a = w.airy_ai(&Decimal::ZERO);
    let b = w.airy_bi(&Decimal::ZERO);
    let root = w.sqrt(&Decimal::from(3));
    assert_eq!(c.mul(&a, &root), c.round(&b));
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    assert_eq!(c.airy_ai(&tiny), c.round(&a));
    assert_eq!(c.airy_bi(&(-tiny)), c.round(&b));
    Ok(())
}

#[test]
fn domains_special_values_and_destination_range() -> Test {
    let mut c = Context::new(16)?;
    assert_eq!(c.airy_ai(&Decimal::INFINITY), Decimal::ZERO);
    assert_eq!(c.airy_ai(&Decimal::NEG_INFINITY), Decimal::ZERO);
    assert_eq!(c.airy_bi(&Decimal::INFINITY), Decimal::INFINITY);
    assert_eq!(c.airy_bi(&Decimal::NEG_INFINITY), Decimal::ZERO);
    assert_eq!(c.airy_bi(&"-NaN7".parse::<Decimal>()?).to_string(), "-NaN7");
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.airy_ai(&"sNaN4".parse::<Decimal>()?).to_string(), "NaN4");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for x in [Decimal::new(-3201, 2), Decimal::from(33)] {
        assert!(c.airy_bi(&x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(513)?] {
        let y = c.airy_ai(&Decimal::ZERO);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 513);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    let mut tiny = Context::new(6)?.with_exponents(-2, 2)?;
    let x = Decimal::from(32);
    assert_eq!(tiny.airy_ai(&x), Decimal::ZERO);
    assert!(
        tiny.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(tiny.airy_bi(&x), Decimal::INFINITY);
    assert_eq!(
        tiny.status(),
        Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
    );
    Ok(())
}
