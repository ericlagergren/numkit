//! Independent Arb enclosures for precision-controlled constants.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type Constant = fn(&mut Context) -> Decimal;

const CONSTANTS: [(&str, Constant); 10] = [
    ("ln_2", Context::ln_2),
    ("ln_10", Context::ln_10),
    ("sqrt_2", Context::sqrt_2),
    ("golden_ratio", Context::golden_ratio),
    ("tau", Context::tau),
    ("frac_pi_2", Context::frac_pi_2),
    ("frac_pi_4", Context::frac_pi_4),
    ("euler_gamma", Context::euler_gamma),
    ("catalan", Context::catalan),
    ("apery", Context::apery),
];

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_bounds() -> Test {
    let mut rows = include_str!("math_constants.txt").lines();
    for (name, op) in CONSTANTS {
        let mut parts = rows.next().unwrap().split_whitespace();
        assert_eq!(parts.next(), Some(name));
        let lo = parts.next().unwrap().parse::<Decimal>()?;
        let hi = parts.next().unwrap().parse::<Decimal>()?;
        assert!(lo < hi);
        for p in [1, 2, 7, 16, 34, 73, 128, 256] {
            for mode in MODES {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let mut reference = cx;
                let expected = reference.round(&lo);
                let flags = reference.clear_status();
                assert!(reference.round(&hi).total_cmp(&expected).is_eq());
                assert_eq!(reference.status(), flags);
                assert!(expected < lo || expected > hi);
                let got = op(&mut cx);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "{name} p={p} {mode:?}: {got} vs {expected}"
                );
                assert_eq!(cx.status(), flags, "{name} p={p} {mode:?}");
            }
        }
    }
    assert!(rows.next().is_none());
    Ok(())
}

#[test]
fn restricted_exponents_and_sticky_flags() -> Test {
    for (name, op) in CONSTANTS {
        let row = include_str!("math_constants.txt")
            .lines()
            .find(|row| row.starts_with(name))
            .unwrap();
        let lo = row.split_whitespace().nth(1).unwrap().parse::<Decimal>()?;
        for mode in MODES {
            let mut cx = Context::new(3)?
                .with_exponents(0, 0)?
                .with_rounding(mode)
                .with_traps(Status::INEXACT);
            cx.raise(Status::DIVISION_BY_ZERO);
            let mut reference = cx;
            assert!(
                op(&mut cx).total_cmp(&reference.round(&lo)).is_eq(),
                "{name} {mode:?}"
            );
            assert_eq!(cx.status(), reference.status(), "{name} {mode:?}");
            assert_eq!(cx.check(), Err(Status::INEXACT));
        }
    }
    Ok(())
}

#[test]
fn exact_contexts() -> Test {
    for (name, op) in CONSTANTS {
        let mut exact = Context::UNLIMITED;
        assert!(op(&mut exact).is_nan(), "{name}");
        if name == "sqrt_2" {
            assert_eq!(exact.status(), Status::INVALID_OPERATION);
        } else {
            assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn e_uses_the_exponential_rounding_rule() -> Test {
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    let inexact = Status::INEXACT | Status::ROUNDED;
    assert_eq!(cx.e(), Decimal::new(272, 2));
    assert_eq!(cx.clear_status(), inexact);
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.exp_certified(&Decimal::ONE), Decimal::new(271, 2));
    assert_eq!(cx.clear_status(), inexact);
    Ok(())
}
