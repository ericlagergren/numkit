//! Real Jacobi elliptic functions and independent theta-function ratios.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, MAX_EXPONENT, Rounding, Status};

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
fn independent_theta_ratios() -> Test {
    let mut rows = 0;
    for line in include_str!("jacobi_elliptic.txt").lines() {
        let [u, m, sl, sh, cl, ch, dl, dh]: [Decimal; 8] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let check = |mut c: Context| {
            let mut oracle = c;
            for (i, (a, b)) in [(&sl, &sh), (&cl, &ch), (&dl, &dh)].into_iter().enumerate() {
                let v = match i {
                    0 => c.jacobi_sn(&u, &m),
                    1 => c.jacobi_cn(&u, &m),
                    _ => c.jacobi_dn(&u, &m),
                };
                let expected = oracle.round(a);
                assert!(expected.total_cmp(&oracle.round(b)).is_eq());
                assert!(
                    v.total_cmp(&expected).is_eq(),
                    "component {i} u={u} m={m} {c:?} got {v}, expected {expected}"
                );
                assert_eq!(c.clear_status(), oracle.clear_status());
            }
        };
        for mode in MODES {
            check(Context::new(34)?.with_rounding(mode));
        }
        if u == Decimal::from(8) || u == Decimal::new(1, -50) {
            check(Context::new(96)?);
        }
        rows += 1;
    }
    assert_eq!(rows, 24);
    Ok(())
}

#[test]
fn parity_and_identities() -> Test {
    let mut c = Context::new(54)?;
    let m = Decimal::new(75, 2);
    for u in [
        Decimal::new(625, 3),
        Decimal::from(3),
        Decimal::from(5),
        Decimal::from(200),
    ] {
        let sn = c.jacobi_sn(&u, &m);
        let cn = c.jacobi_cn(&u, &m);
        let dn = c.jacobi_dn(&u, &m);
        assert_eq!(sn, -c.jacobi_sn(&(-&u), &m));
        assert_eq!(cn, c.jacobi_cn(&(-&u), &m));
        assert_eq!(dn, c.jacobi_dn(&(-&u), &m));
        let q = c.mul(&sn, &sn);
        let mq = c.mul(&q, &m);
        let mut lower = Context::new(51)?;
        assert_eq!(lower.round(&c.fma(&cn, &cn, &q)), Decimal::ONE);
        assert_eq!(lower.round(&c.fma(&dn, &dn, &mq)), Decimal::ONE);
    }
    Ok(())
}

#[test]
fn limiting_parameters() -> Test {
    let mut c = Context::new(32)?;
    let mut high = Context::new(80)?;
    let u = Decimal::new(-225, 2);
    assert_eq!(c.jacobi_sn(&u, &Decimal::ZERO), c.round(&high.sin(&u)));
    assert_eq!(c.jacobi_cn(&u, &Decimal::ZERO), c.round(&high.cos(&u)));
    assert_eq!(c.jacobi_sn(&u, &Decimal::ONE), c.round(&high.tanh(&u)));
    let cosh = high.cosh(&u);
    let sech = c.div(&Decimal::ONE, &cosh);
    assert_eq!(c.jacobi_cn(&u, &Decimal::ONE), sech);
    assert_eq!(c.jacobi_dn(&u, &Decimal::ONE), sech);
    Ok(())
}

#[test]
fn exact_and_special_values() -> Test {
    let mut c = Context::UNLIMITED;
    let m = Decimal::new(5, 1);
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert!(c.jacobi_sn(&zero, &m).total_cmp(&zero).is_eq());
        assert_eq!(c.jacobi_cn(&zero, &m), Decimal::ONE);
        assert_eq!(c.jacobi_dn(&zero, &m), Decimal::ONE);
        assert_eq!(c.jacobi_dn(&Decimal::from(8), &zero), Decimal::ONE);
    }
    assert_eq!(
        c.jacobi_dn(&"-NaN17".parse::<Decimal>()?, &m).to_string(),
        "-NaN17"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    for bad in [Decimal::INFINITY, Decimal::NEG_INFINITY, "sNaN9".parse()?] {
        assert!(c.jacobi_sn(&bad, &m).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.jacobi_cn(&Decimal::ZERO, &bad).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn strict_corrections_and_underflow() -> Test {
    let x = Decimal::new(1, 3000);
    let m = Decimal::new(5, 1);
    let mut c = Context::new(17)?.with_rounding(Rounding::Floor);
    c.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(c.jacobi_sn(&x, &m), c.next_minus(&x));
    assert_eq!(c.jacobi_cn(&x, &m), c.next_minus(&Decimal::ONE));
    assert_eq!(c.jacobi_dn(&x, &m), c.next_minus(&Decimal::ONE));
    assert_eq!(
        c.jacobi_dn(&Decimal::from(7), &x),
        c.next_minus(&Decimal::ONE)
    );
    assert_eq!(
        c.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::DIVISION_BY_ZERO
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.jacobi_sn(&(-&x), &m), -c.next_minus(&x));
    assert_eq!(c.jacobi_cn(&x, &m), Decimal::ONE);
    assert_eq!(c.jacobi_dn(&x, &m), Decimal::ONE);
    let mut narrow = c.with_exponents(-3, 3)?.with_traps(Status::INEXACT);
    assert_eq!(narrow.jacobi_sn(&x, &m), narrow.next_plus(&Decimal::ZERO));
    assert!(
        narrow
            .status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    Ok(())
}

#[test]
fn limits_and_unresolved_rounding() -> Test {
    let x = Decimal::ONE;
    let mut c = Context::DEFAULT;
    for bad in [Decimal::new(-1, 3), Decimal::new(101, 2)] {
        assert!(c.jacobi_cn(&x, &bad).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let m = Decimal::new(5, 1);
    let mut high = Context::new(300)?;
    let k = high.elliptic_k(&m);
    // A quotient too large for a context fails before materialization.
    let huge = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    assert!(c.jacobi_sn(&huge, &m).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let near = high.mul(&k, &Decimal::from(10));
    let sn = c.jacobi_sn(&near, &m);
    assert!(sn.is_finite() && !sn.is_zero() && sn.abs() < Decimal::new(1, 295));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.jacobi_dn(&x, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    // The input is above a rounding boundary by less than 256 digits can resolve.
    let hard: Decimal = format!("1.{}1e-400", "0".repeat(300)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(c.jacobi_sn(&hard, &x), c.round(&hard));
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn sech_beyond_exponential_range() -> Test {
    let huge: Decimal = "1e100".parse()?;
    for mode in MODES {
        let mut c = Context::new(40)?.with_rounding(mode);
        let mut oracle = c;
        let expected = oracle.signal_underflow(false);
        assert_eq!(c.jacobi_cn(&huge, &Decimal::ONE), expected);
        assert_eq!(c.clear_status(), oracle.status());
        assert_eq!(c.jacobi_dn(&huge, &Decimal::ONE), expected);
        assert_eq!(c.clear_status(), oracle.status());
    }
    Ok(())
}
