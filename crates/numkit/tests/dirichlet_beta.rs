//! Dirichlet beta, the nonprincipal L-function modulo four.
#![cfg(feature = "alloc")]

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
fn independent_acb_character_values() -> Test {
    let mut rows = 0;
    for line in include_str!("dirichlet_beta.txt").lines() {
        let [s, a, b]: [Decimal; 3] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let check = |mut c: Context| {
            let mut oracle = c;
            let expected = oracle.round(&a);
            assert!(expected.total_cmp(&oracle.round(&b)).is_eq());
            let result = c.dirichlet_beta(&s);
            assert_eq!(result, expected, "s={s} {c:?}");
            assert_eq!(c.status(), oracle.status(), "s={s} {c:?}");
        };
        if s <= Decimal::ZERO {
            check(Context::UNLIMITED);
        }
        for mode in MODES {
            check(Context::new(34)?.with_rounding(mode));
        }
        if s == Decimal::new(5, 1) || s == Decimal::from(3) || s == Decimal::from(215) {
            check(Context::new(96)?);
        }
        rows += 1;
    }
    assert_eq!(rows, 24);
    Ok(())
}

#[test]
fn known_constants_and_order() -> Test {
    let mut c = Context::new(48)?;
    let mut high = Context::new(72)?;
    let pi = high.pi();
    let cube = high.powi(&pi, 3);
    assert_eq!(
        c.dirichlet_beta(&Decimal::ONE),
        c.div(&pi, &Decimal::from(4))
    );
    assert_eq!(c.dirichlet_beta(&Decimal::from(2)), c.catalan());
    assert_eq!(
        c.dirichlet_beta(&Decimal::from(3)),
        c.div(&cube, &Decimal::from(32))
    );
    let mut previous = Decimal::new(5, 1);
    for s in 1..=24 {
        let x = c.dirichlet_beta(&Decimal::from(s));
        assert!(previous < x && x < Decimal::ONE);
        previous = x;
    }
    Ok(())
}

#[test]
fn tiny_and_huge_arguments() -> Test {
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let mut c = Context::new(17)?.with_rounding(Rounding::Floor);
    let half = Decimal::new(5, 1);
    c.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(c.dirichlet_beta(&tiny), half);
    assert_eq!(c.dirichlet_beta(&huge), c.next_minus(&Decimal::ONE));
    assert_eq!(
        c.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::DIVISION_BY_ZERO
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.dirichlet_beta(&tiny), c.next_plus(&half));
    assert_eq!(c.dirichlet_beta(&huge), Decimal::ONE);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // A subnormal destination can round half to zero. The tiny correction
    // makes the exact beta strictly greater than the midpoint.
    let mut narrow = Context::new(1)?
        .with_exponents(0, 0)?
        .with_traps(Status::INEXACT);
    assert_eq!(narrow.dirichlet_beta(&tiny), Decimal::ONE);
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    Ok(())
}

#[test]
fn specials_and_limits() -> Test {
    let mut c = Context::UNLIMITED;
    for s in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.dirichlet_beta(&s), Decimal::new(5, 1));
    }
    for s in ["-1", "-3.00", "-99999"] {
        assert_eq!(c.dirichlet_beta(&s.parse::<Decimal>()?), Decimal::ZERO);
    }
    assert_eq!(c.dirichlet_beta(&Decimal::INFINITY), Decimal::ONE);
    assert_eq!(
        c.dirichlet_beta(&"-NaN7".parse::<Decimal>()?).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    for s in [Decimal::NEG_INFINITY, "sNaN8".parse()?] {
        assert!(c.dirichlet_beta(&s).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for mut c in [Context::UNLIMITED, Context::new(97)?] {
        assert!(c.dirichlet_beta(&Decimal::ONE).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut c = Context::DEFAULT;
    for s in [
        Decimal::from(-258),
        Decimal::new(-5, 1),
        Decimal::new(-1, -1000),
    ] {
        assert!(c.dirichlet_beta(&s).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn rounded_euler_numbers_and_traps() -> Test {
    let mut c = Context::new(1)?;
    let s = Decimal::from(-4);
    assert_eq!(c.dirichlet_beta(&s), Decimal::from(2));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::HalfUp;
    assert_eq!(c.dirichlet_beta(&s), Decimal::from(3));
    let mut narrow = Context::new(5)?
        .with_exponents(-2, 2)?
        .with_traps(Status::OVERFLOW);
    assert_eq!(
        narrow.dirichlet_beta(&Decimal::from(-10)),
        Decimal::NEG_INFINITY
    );
    assert_eq!(narrow.check(), Err(Status::OVERFLOW));
    Ok(())
}

#[test]
fn unresolved_rounding_midpoint() -> Test {
    // The independent enclosure places beta(s) less than 10^-280 below
    // 0.75, a midpoint at one digit. Stop at the working precision cap.
    let s: Decimal = include_str!("dirichlet_beta_hard.txt").trim().parse()?;
    let mut c = Context::new(1)?;
    assert!(c.dirichlet_beta(&s).is_nan());
    assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
