//! Scalar first- and second-kind Bessel functions beyond the old argument limit.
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
fn strict_arb_enclosures() -> Test {
    let mut count = 0;
    for line in include_str!("bessel_large.txt").lines() {
        let [group, kind, order, arg, digits, lower, upper]: [&str; 7] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let n = order.parse()?;
        let x: Decimal = arg.parse()?;
        let p = digits.parse()?;
        if group == "limit" {
            let mut cx = Context::new(p)?;
            let result = match kind {
                "j" => cx.bessel_j(n, &x),
                "y" => cx.bessel_y(n, &x),
                _ => return Err("unexpected limit case".into()),
            };
            assert!(result.is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
            continue;
        }
        let modes: &[Rounding] = match group {
            "all" => &MODES,
            "directed" => &[Rounding::Ceiling, Rounding::Floor],
            "nearest" => &[Rounding::HalfEven],
            _ => return Err("bad mode group".into()),
        };
        let lo: Decimal = lower.parse()?;
        let hi: Decimal = upper.parse()?;
        for &mode in modes {
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut reference = c;
            let want = reference.round(&lo);
            let status = reference.clear_status();
            assert!(want.total_cmp(&reference.round(&hi)).is_eq());
            assert_eq!(reference.status(), status);
            assert_eq!(status, Status::INEXACT | Status::ROUNDED);
            let got = match kind {
                "j" => c.bessel_j(n, &x),
                "i" => c.bessel_i(n, &x),
                "y" => c.bessel_y(n, &x),
                "k" => c.bessel_k(n, &x),
                _ => return Err("bad function".into()),
            };
            assert!(
                got.total_cmp(&want).is_eq(),
                "{kind}({n}, {x}) {mode:?}: {got} != {want}"
            );
            assert_eq!(c.status(), status);
            count += 1;
        }
    }
    assert_eq!(count, 104);
    Ok(())
}

#[test]
fn guard_budgets_and_sparse_input() -> Test {
    let mut c = Context::new(34)?;
    let huge: Decimal = "1e999999999".parse()?;
    for x in [Decimal::new(92801, 2), huge.clone()] {
        assert!(c.bessel_i(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for x in ["1e1572865".parse()?, huge.clone()] {
        assert!(c.bessel_j(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(c.bessel_y(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for x in [Decimal::new(33601, 2), huge] {
        assert!(c.bessel_k(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn exact_dyadic_phases() -> Test {
    let mut count = 0;
    for line in include_str!("bessel_phase.txt").lines() {
        let [k, e, op, lower, upper]: [&str; 5] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let x = Decimal::from(numkit::BigUint::from(k.parse::<u32>()?) << e.parse::<usize>()?);
        let lo: Decimal = lower.parse()?;
        let hi: Decimal = upper.parse()?;
        let mut c = Context::new(48)?;
        let mut reference = c;
        let want = reference.round(&lo);
        assert!(want.total_cmp(&reference.round(&hi)).is_eq());
        let got = match op {
            "j0" => c.bessel_j(0, &x),
            "j1" => c.bessel_j(1, &x),
            "y0" => c.bessel_y(0, &x),
            "y1" => c.bessel_y(1, &x),
            _ => return Err("bad function".into()),
        };
        assert!(
            got.total_cmp(&want).is_eq(),
            "{op}({k}·2^{e}) {got} != {want}"
        );
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
        count += 1;
    }
    assert_eq!(count, 8);
    Ok(())
}
