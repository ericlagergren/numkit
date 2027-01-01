//! Complete real elliptic integrals in the parameter convention.
#![cfg(feature = "special")]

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
fn independent_mpmath_values() -> Test {
    let mut count = 0;
    for row in include_str!("elliptic_integrals.txt").lines() {
        let mut fields = row.split_whitespace();
        let [m, k, e] = [(); 3].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        for r in MODES {
            let mut c = Context::new(40)?.with_rounding(r);
            let mut expected = c;
            assert_eq!(
                c.elliptic_k(&m),
                expected.round(&k),
                "K({m}) {r:?} {:?}",
                c.status()
            );
            assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
            assert_eq!(
                c.elliptic_e(&m),
                expected.round(&e),
                "E({m}) {r:?} {:?}",
                c.status()
            );
            assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        }
        count += 1;
    }
    assert_eq!(count, 17);
    Ok(())
}

#[test]
fn legendre_relation_at_maximum_precision() -> Test {
    let mut w = Context::new(512)?;
    let mut c = Context::new(504)?;
    let m = Decimal::new(8125, 4);
    let complement = w.sub(&Decimal::ONE, &m);
    let k = w.elliptic_k(&m);
    let e = w.elliptic_e(&m);
    let kp = w.elliptic_k(&complement);
    let ep = w.elliptic_e(&complement);
    let first = w.mul(&k, &ep);
    let second = w.fma(&e, &kp, &first);
    let relation = c.fma(&(-k), &kp, &second);
    assert_eq!(relation, c.frac_pi_2());
    Ok(())
}

#[test]
fn one_sided_near_one_and_large_negative_parameters() -> Test {
    let mut c = Context::new(26)?;
    let mut w = Context::new(46)?;
    let m: Decimal = format!("0.{}", "9".repeat(5000)).parse()?;
    // K(1−y) ~ ln(4/√y). Here even y ln(y) is below 10^-4990.
    let asymptote = w.ln(&"4e2500".parse::<Decimal>()?);
    assert_eq!(c.elliptic_k(&m), c.round(&asymptote));
    c.rounding = Rounding::Floor;
    assert_eq!(c.elliptic_e(&m), Decimal::ONE);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.elliptic_e(&m), c.next_plus(&Decimal::ONE));

    let huge: Decimal = "-1e999999999999999998".parse()?;
    let root: Decimal = "1e499999999999999999".parse()?;
    assert_eq!(c.elliptic_e(&huge), c.next_plus(&root));
    c.rounding = Rounding::Floor;
    assert_eq!(c.elliptic_e(&huge), root);
    let log = w.ln(&"4e499999999999999999".parse::<Decimal>()?);
    assert_eq!(c.elliptic_k(&huge), c.div(&log, &root));
    assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn domain_special_inputs_and_status() -> Test {
    let mut c = Context::DEFAULT;
    assert_eq!(c.elliptic_e(&Decimal::ONE), Decimal::ONE);
    assert_eq!(c.elliptic_k(&Decimal::NEG_INFINITY), Decimal::ZERO);
    assert_eq!(c.elliptic_e(&Decimal::NEG_INFINITY), Decimal::INFINITY);
    assert_eq!(
        c.elliptic_k(&"-NaN7".parse::<Decimal>()?).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.elliptic_e(&"sNaN8".parse::<Decimal>()?).to_string(),
        "NaN8"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(c.elliptic_k(&Decimal::ONE), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    for m in [Decimal::INFINITY, Decimal::new(1001, 3)] {
        assert!(c.elliptic_e(&m).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.elliptic_k(&m).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn limits_and_destination_flags() -> Test {
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.elliptic_e(&(-Decimal::ONE)).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(c.elliptic_e(&Decimal::ONE), Decimal::ONE);
    }
    let mut c = Context::new(5)?.with_exponents(-2, 2)?;
    let m: Decimal = "-1e1000".parse()?;
    assert_eq!(c.elliptic_e(&m), Decimal::INFINITY);
    assert_eq!(
        c.clear_status(),
        Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
    );
    assert_eq!(c.elliptic_k(&m), Decimal::ZERO);
    assert!(c.status().contains(Status::UNDERFLOW | Status::SUBNORMAL));
    Ok(())
}
