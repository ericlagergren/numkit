//! Incomplete Legendre integrals and independent Arb references.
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
fn independent_arb_bounds() -> Test {
    let mut rows = 0;
    for line in include_str!("elliptic_incomplete.txt").lines() {
        let [phi, m, n, fl, fh, el, eh, pl, ph]: [Decimal; 9] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let check = |mut c: Context| {
            let mut oracle = c;
            for (i, (a, b)) in [(&fl, &fh), (&el, &eh), (&pl, &ph)].into_iter().enumerate() {
                let v = match i {
                    0 => c.elliptic_f(&phi, &m),
                    1 => c.elliptic_e_inc(&phi, &m),
                    _ => c.elliptic_pi_inc(&n, &phi, &m),
                };
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                let expected = oracle.round(a);
                assert!(expected.total_cmp(&oracle.round(b)).is_eq());
                assert!(
                    v.total_cmp(&expected).is_eq(),
                    "integral {i} n={n} phi={phi} m={m} {c:?} got {v}, expected {expected}"
                );
            }
        };
        for mode in MODES {
            check(Context::new(34)?.with_rounding(mode));
        }
        if phi == Decimal::ONE && m == Decimal::new(5, 1) {
            check(Context::new(96)?);
        }
        rows += 1;
    }
    assert_eq!(rows, 11);
    Ok(())
}

#[test]
fn identities_and_odd_symmetry() -> Test {
    let mut c = Context::new(38)?;
    let phi = Decimal::new(625, 3);
    let m = Decimal::new(-75, 2);
    let n = Decimal::new(4, 1);
    assert_eq!(
        c.elliptic_f(&phi, &m),
        c.elliptic_pi_inc(&Decimal::ZERO, &phi, &m)
    );
    assert_eq!(c.elliptic_f(&phi, &m), -c.elliptic_f(&(-&phi), &m));
    assert_eq!(c.elliptic_e_inc(&phi, &m), -c.elliptic_e_inc(&(-&phi), &m));
    assert_eq!(
        c.elliptic_pi_inc(&n, &phi, &m),
        -c.elliptic_pi_inc(&n, &(-&phi), &m)
    );
    let mut high = Context::new(90)?;
    assert_eq!(
        c.elliptic_e_inc(&phi, &Decimal::ONE),
        c.round(&high.sin(&phi))
    );
    assert_eq!(
        c.elliptic_pi_inc(&Decimal::ONE, &phi, &Decimal::ZERO),
        c.round(&high.tan(&phi))
    );
    let sine = high.sin(&phi);
    assert_eq!(
        c.elliptic_f(&phi, &Decimal::ONE),
        c.round(&high.atanh(&sine))
    );
    Ok(())
}

#[test]
fn exact_and_special_inputs() -> Test {
    let mut c = Context::UNLIMITED;
    let zero = Decimal::ZERO;
    let phi = Decimal::new(-15, 2);
    for x in [zero.clone(), -Decimal::ZERO] {
        assert!(c.elliptic_f(&x, &phi).total_cmp(&x).is_eq());
        assert!(c.elliptic_e_inc(&x, &phi).total_cmp(&x).is_eq());
        assert!(c.elliptic_pi_inc(&phi, &x, &phi).total_cmp(&x).is_eq());
    }
    assert_eq!(c.elliptic_f(&phi, &zero), phi);
    assert_eq!(c.elliptic_e_inc(&phi, &zero), phi);
    assert_eq!(c.elliptic_pi_inc(&zero, &phi, &zero), phi);
    assert_eq!(
        c.elliptic_f(&phi, &"-NaN6".parse::<Decimal>()?).to_string(),
        "-NaN6"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    for x in [Decimal::INFINITY, Decimal::NEG_INFINITY, "sNaN7".parse()?] {
        assert!(c.elliptic_e_inc(&x, &phi).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.elliptic_pi_inc(&x, &phi, &phi).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn tiny_amplitudes_and_traps() -> Test {
    let x = Decimal::new(1, 3000);
    let m = Decimal::new(5, 1);
    let mut c = Context::new(17)?.with_rounding(Rounding::Floor);
    c.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(c.elliptic_f(&x, &m), x);
    assert_eq!(c.elliptic_e_inc(&x, &m), c.next_minus(&x));
    assert_eq!(c.elliptic_pi_inc(&(-&m), &x, &m), c.next_minus(&x));
    assert_eq!(
        c.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::DIVISION_BY_ZERO
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.elliptic_f(&x, &m), c.next_plus(&x));
    assert_eq!(c.elliptic_e_inc(&x, &m), x);
    // A vanishing cubic correction still leaves a positive fifth-order term.
    assert_eq!(
        c.elliptic_pi_inc(&Decimal::new(25, 2), &x, &(-&m)),
        c.next_plus(&x)
    );
    let mut narrow = c.with_exponents(-3, 3)?.with_traps(Status::INEXACT);
    assert_eq!(
        narrow.elliptic_e_inc(&x, &m),
        narrow.next_plus(&Decimal::ZERO)
    );
    assert!(
        narrow
            .status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    Ok(())
}

#[test]
fn limits_and_undecided_rounding() -> Test {
    let one = Decimal::ONE;
    let mut c = Context::DEFAULT;
    for bad in [Decimal::new(-101, 2), Decimal::from(2)] {
        assert!(c.elliptic_f(&bad, &one).is_nan());
        assert!(c.elliptic_e_inc(&one, &bad).is_nan());
        assert!(c.elliptic_pi_inc(&bad, &one, &one).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.elliptic_pi_inc(&one, &one, &one).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let hard: Decimal = format!("0.{}e-400", "9".repeat(300)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(c.elliptic_f(&hard, &one), c.round(&hard));
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
