//! Weierstrass elliptic function from real invariants.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_period_references() -> Test {
    let mut rows = 0;
    for line in include_str!("weierstrass_p.txt").lines() {
        let [x, g2, g3, a, b]: [Decimal; 5] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let check = |mut c: Context| {
            let mut oracle = c;
            let expected = oracle.round(&a);
            assert!(expected.total_cmp(&oracle.round(&b)).is_eq());
            let v = c.weierstrass_p(&x, &g2, &g3);
            assert!(
                v.total_cmp(&expected).is_eq(),
                "x={x} g2={g2} g3={g3} {c:?} got {v}, expected {expected}"
            );
            assert_eq!(c.clear_status(), oracle.clear_status());
        };
        for mode in MODES {
            check(Context::new(34)?.with_rounding(mode));
        }
        check(Context::new(96)?);
        rows += 1;
    }
    assert_eq!(rows, 17);
    Ok(())
}

#[test]
fn symmetry_and_scaling() -> Test {
    let mut c = Context::new(48)?;
    let x = Decimal::new(625, 3);
    let a = Decimal::from(2);
    let b = Decimal::from(-1);
    let y = c.weierstrass_p(&x, &a, &b);
    assert_eq!(c.weierstrass_p(&(-&x), &a, &b), y);
    let mut high = Context::new(80)?;
    let scaled = high.weierstrass_p(
        &Decimal::new(3125, 4),
        &Decimal::from(32),
        &Decimal::from(-64),
    );
    assert_eq!(c.div(&scaled, &Decimal::from(4)), y);
    Ok(())
}

#[test]
fn strict_corrections_near_pole() -> Test {
    let x = Decimal::new(1, 3000);
    let z = Decimal::ZERO;
    let p = Decimal::new(1, -6000);
    let mut c = Context::new(29)?.with_rounding(Rounding::Floor);
    assert_eq!(c.weierstrass_p(&x, &Decimal::ONE, &z), p);
    assert_eq!(c.weierstrass_p(&x, &(-Decimal::ONE), &z), c.next_minus(&p));
    assert_eq!(c.weierstrass_p(&x, &z, &(-Decimal::ONE)), c.next_minus(&p));
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.weierstrass_p(&x, &z, &Decimal::ONE), c.next_plus(&p));
    // The g2*x⁴/20 and g3*x⁶/28 terms cancel. The remainder is positive.
    let g2 = Decimal::new(5, 6000);
    let g3 = Decimal::from(-7);
    assert_eq!(c.weierstrass_p(&x, &g2, &g3), c.next_plus(&p));
    assert_eq!(c.weierstrass_p(&x, &(-g2), &(-g3)), c.next_plus(&p));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut narrow = c.with_exponents(-6, 6)?.with_traps(Status::OVERFLOW);
    assert_eq!(
        narrow.weierstrass_p(&x, &z, &Decimal::ONE),
        Decimal::INFINITY
    );
    assert_eq!(narrow.check(), Err(Status::OVERFLOW));
    assert!(narrow.status().contains(Status::INEXACT | Status::ROUNDED));
    Ok(())
}

#[test]
fn zeros_degeneracy_and_special_values() -> Test {
    let mut c = Context::UNLIMITED;
    let m = Decimal::from(3);
    let z = Decimal::ZERO;
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.weierstrass_p(&x, &m, &z), Decimal::INFINITY);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        assert_eq!(c.weierstrass_p(&x, &z, &z), Decimal::INFINITY);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    }
    assert_eq!(
        c.weierstrass_p(&Decimal::from(-2), &z, &z),
        Decimal::new(25, 2)
    );
    assert_eq!(
        c.weierstrass_p(&m, &"-NaN3".parse::<Decimal>()?, &z)
            .to_string(),
        "-NaN3"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    for bad in [Decimal::INFINITY, Decimal::NEG_INFINITY, "sNaN42".parse()?] {
        assert!(c.weierstrass_p(&bad, &m, &z).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.weierstrass_p(&z, &m, &bad).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn work_limits_and_undecided_rounding() -> Test {
    let x = Decimal::ONE;
    let mut c = Context::DEFAULT;
    for bad in [Decimal::new(-40001, 4), Decimal::from(5)] {
        assert!(c.weierstrass_p(&x, &bad, &x).is_nan());
        assert!(c.weierstrass_p(&x, &x, &bad).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.weierstrass_p(&x, &x, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let hard: Decimal = format!("1.{}1e-400", "0".repeat(300)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(
        c.weierstrass_p(&hard, &x, &x),
        c.next_minus(&"1e800".parse::<Decimal>()?)
    );
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn enclosure_crossing_validity_boundary_refines() -> Test {
    let x: Decimal = format!("0.{}", "9".repeat(100)).parse()?;
    let mut c = Context::new(20)?;
    let mut oracle = c;
    let g: Decimal = format!("4.{}1", "0".repeat(100)).parse()?;
    let result = c.weierstrass_p(&x, &g, &Decimal::ZERO);
    assert!(result.is_finite());
    assert_eq!(
        result,
        oracle.weierstrass_p(&Decimal::ONE, &Decimal::from(4), &Decimal::ZERO)
    );
    Ok(())
}
