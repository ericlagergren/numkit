//! Complete Π against independent Acb brackets and reduction identities.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn acb_brackets_and_directed_rounding() -> Test {
    let mut count = 0;
    for row in include_str!("elliptic_third.txt").lines() {
        let mut fields = row.split_whitespace();
        let [n, m, low, high] = [(); 4].map(|_| fields.next().unwrap().parse::<D>().unwrap());
        assert!(low < high);
        for p in [1, 40, 512] {
            if p == 512 && n != D::new(37, 2) {
                continue;
            }
            for mode in MODES {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let mut reference = cx;
                let expected = reference.round(&low);
                assert_eq!(expected, reference.round(&high));
                let result = cx.elliptic_pi(&n, &m);
                assert_eq!(
                    result,
                    expected,
                    "Π({n}|{m}) p={p} {mode:?} {:?}",
                    cx.status()
                );
                assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
                count += 1;
            }
        }
    }
    assert_eq!(count, 390);
    Ok(())
}

#[test]
fn reductions_and_parameter_order() -> Test {
    let mut c = Context::new(35)?;
    for x in [D::from(-2), D::new(1, 1), D::new(999, 3)] {
        assert_eq!(c.elliptic_pi(&D::ZERO, &x), c.elliptic_k(&x));
        // Π(m|m) = E(m)/(1−m).
        let mut work = Context::new(75)?;
        let e = work.elliptic_e(&x);
        let d = work.sub(&D::ONE, &x);
        assert_eq!(c.elliptic_pi(&x, &x), c.div(&e, &d));
    }
    // Π(3/4|0) = π. Interchanging the inputs would give K(3/4).
    let n = D::new(75, 2);
    assert_eq!(c.elliptic_pi(&n, &D::ZERO), c.pi());
    assert_ne!(c.elliptic_pi(&D::ZERO, &n), c.pi());
    Ok(())
}

#[test]
fn boundaries_and_flags() -> Test {
    let mut c = Context::new(12)?;
    for (n, m) in [(D::ONE, D::ZERO), (D::ONE, D::ONE), (D::from(-1), D::ONE)] {
        assert_eq!(c.elliptic_pi(&n, &m), D::INFINITY);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    }
    for (n, m) in [
        (D::from(2), D::ZERO),
        (D::ONE, D::INFINITY),
        (D::from(-2), D::from(2)),
        (D::NEG_INFINITY, D::ONE),
        (D::ONE, D::NEG_INFINITY),
    ] {
        assert!(c.elliptic_pi(&n, &m).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for (n, m) in [(D::NEG_INFINITY, D::ZERO), (D::from(-2), D::NEG_INFINITY)] {
        assert_eq!(c.elliptic_pi(&n, &m), D::ZERO);
        assert_eq!(c.clear_status(), Status::EMPTY);
    }
    assert_eq!(
        c.elliptic_pi(&D::ONE, &"-NaN7".parse::<D>()?).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.elliptic_pi(&"sNaN8".parse::<D>()?, &D::ZERO).to_string(),
        "NaN8"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(cx.elliptic_pi(&D::new(5, 1), &D::ZERO).is_nan());
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut cx = Context::new(5)?.with_exponents(-2, 2)?;
    assert_eq!(cx.elliptic_pi(&D::new(99999999, 8), &D::ZERO), D::INFINITY);
    assert!(cx.status().contains(Status::OVERFLOW));
    assert_eq!(
        cx.elliptic_pi(&D::from(-1), &"-1e1000".parse::<D>()?),
        D::ZERO
    );
    assert!(cx.status().contains(Status::UNDERFLOW | Status::OVERFLOW));
    Ok(())
}
