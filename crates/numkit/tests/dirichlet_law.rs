//! Dirichlet densities, exact simplex checks and raw moment identities.
#![cfg(feature = "alloc")]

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
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_gamma_products() -> Test {
    // Independent mpmath at 200 and 275 digits. Multiply gamma(total)
    // by each x^(a−1)/gamma(a), then take a log of that result.
    let parse = |s: &str| {
        s.split_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()
    };
    let mut seen = 0;
    for line in include_str!("dirichlet_law.txt").lines() {
        let fields: Vec<_> = line.split('|').collect();
        let a = parse(fields[0])?;
        let x = parse(fields[1])?;
        let density = fields[2].parse::<D>()?;
        let log = fields[3].parse::<D>()?;
        for p in [24, 96] {
            let mut cx = Context::new(p)?;
            let mut reference = cx;
            assert_eq!(
                cx.dirichlet_pdf(&x, &a),
                reference.round(&density),
                "{line} p={p}"
            );
            assert_eq!(
                cx.dirichlet_log_pdf(&x, &a),
                reference.round(&log),
                "{line} p={p}"
            );
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            if x.len() == 2 && p == 24 {
                assert_eq!(cx.beta_pdf(&x[0], &a[0], &a[1]), reference.round(&density));
            }
        }
        seen += 1;
    }
    assert_eq!(seen, 6);
    Ok(())
}

#[test]
fn exact_polynomial_and_simplex() -> Test {
    let mut c = Context::UNLIMITED;
    let x = [D::new(2, 1), D::new(3, 1), D::new(5, 1)];
    let a = [2, 3, 4].map(D::from);
    // 8!/(1!2!3!) × 0.2 × 0.3² × 0.5³.
    assert_eq!(c.dirichlet_pdf(&x, &a), D::new(756, 2));
    let mut uniform = vec![D::ONE; 64];
    let coords = vec![D::new(15625, 6); 64];
    let mut factorial = D::ONE;
    for k in 2..=63 {
        factorial = &factorial * D::from(k);
    }
    assert_eq!(c.dirichlet_pdf(&coords, &uniform), factorial);
    uniform.fill(D::from(2));
    let mut exact = D::ONE;
    for k in 2..=127 {
        exact = &exact * D::from(k);
    }
    for v in &coords {
        exact = &exact * v;
    }
    assert_eq!(c.dirichlet_pdf(&coords, &uniform), exact);
    assert!(c.status().is_empty());

    let tiny: D = "1e-256".parse()?;
    let rest: D = format!("0.{}", "9".repeat(256)).parse()?;
    let x = [tiny, rest];
    let a = [D::from(2), D::ONE];
    assert_eq!(c.dirichlet_pdf(&x, &a), "2e-256".parse::<D>()?);
    // At p=1 both invalid sums would round to one.
    let mut short = Context::new(1)?;
    for err in [[D::ONE, x[0].clone()], [x[1].clone(), D::ZERO]] {
        assert!(short.dirichlet_pdf(&err, &a).is_nan());
        assert_eq!(short.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn zeros_poles_and_path_dependence() -> Test {
    let mut c = Context::new(12)?;
    let half = D::new(5, 1);
    for zero in [D::ZERO, -D::ZERO, "-0e-999999999".parse()?] {
        let x = [zero.clone(), zero, D::ONE];
        for (a, pole) in [(D::from(2), false), (half.clone(), true)] {
            let shapes = [a, D::ONE, D::from(3)];
            let density = c.dirichlet_pdf(&x, &shapes);
            let log = c.dirichlet_log_pdf(&x, &shapes);
            if pole {
                assert_eq!(density, D::INFINITY);
                assert_eq!(log, D::INFINITY);
                assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
            } else {
                assert_eq!(density, D::ZERO);
                assert_eq!(log, -D::INFINITY);
                assert!(c.status().is_empty());
            }
        }
        let mixed = [D::from(2), half.clone(), D::ONE];
        assert!(c.dirichlet_pdf(&x, &mixed).is_nan());
        assert!(c.dirichlet_log_pdf(&x, &mixed).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert_eq!(
            c.dirichlet_pdf(&x, &[D::ONE, D::ONE, half.clone()]),
            D::new(75, 2)
        );
        assert!(c.status().is_empty());
    }
    Ok(())
}

#[test]
fn exact_ratio_moments() -> Test {
    let alpha = [D::new(5, 1), D::new(15, 1), D::from(2)];
    for mode in MODES {
        for p in [1, 2, 8] {
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut expected = c;
            for (value, n, d) in [
                (c.dirichlet_mean(&alpha, 0), 1, 8),
                (c.dirichlet_covariance(&alpha, 0, 0), 7, 320),
                (c.dirichlet_covariance(&alpha, 0, 1), -3, 320),
                (c.dirichlet_covariance(&alpha, 2, 0), -1, 80),
                (c.dirichlet_moment(&alpha, &[2, 1, 0]), 3, 320),
                (c.dirichlet_moment(&[D::ONE, D::ONE], &[64, 0]), 1, 65),
                (c.dirichlet_moment(&alpha, &[0, 0, 0]), 1, 1),
            ] {
                assert_eq!(value, expected.div(&D::from(n), &D::from(d)));
            }
            assert_eq!(c.status(), expected.status());
        }
    }
    Ok(())
}

#[test]
fn log_density_survives_range_clipping() -> Test {
    let mut cx = Context::new(16)?.with_exponents(-4, 4)?;
    let half = D::new(5, 1);
    let x = [half.clone(), half];
    let small = [D::from(120), D::ONE];
    assert_eq!(cx.dirichlet_pdf(&x, &small), D::ZERO);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let log = cx.dirichlet_log_pdf(&x, &small);
    assert!(log < D::from(-77) && log > D::from(-78));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let shapes = vec![D::ONE; 10];
    let coords = vec![D::new(1, 1); 10];
    assert_eq!(cx.dirichlet_pdf(&coords, &shapes), D::INFINITY);
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let log = cx.dirichlet_log_pdf(&coords, &shapes);
    assert!(log > D::from(12) && log < D::from(13));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn invalid_parameters_and_budgets() -> Test {
    let mut c = Context::new(20)?;
    let a = [D::ONE, D::ONE];
    let x = [D::new(5, 1), D::new(5, 1)];
    assert_eq!(c.dirichlet_log_pdf(&x, &a), D::ZERO);
    assert!(c.status().is_empty());
    for z in [
        c.dirichlet_pdf(&[], &[]),
        c.dirichlet_pdf(&x, &a[..1]),
        c.dirichlet_pdf(&[D::from(2), -D::ONE], &a),
        c.dirichlet_pdf(&x, &[D::ZERO, D::ONE]),
        c.dirichlet_pdf(&x, &[D::ONE, D::INFINITY]),
        c.dirichlet_moment(&a, &[0]),
        c.dirichlet_covariance(&a, 0, 2),
        c.dirichlet_mean(&a, 2),
    ] {
        assert!(z.is_nan());
    }
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.dirichlet_mean(&[D::ONE, D::NAN], 0).is_nan());
    assert!(c.status().is_empty());
    let q = c.dirichlet_pdf(&[D::NAN, D::ONE], &["sNaN789".parse()?, D::ONE]);
    assert_eq!(q.to_string(), "NaN789");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.dirichlet_mean(&vec![D::ONE; 65], 1).is_nan());
    assert!(c.dirichlet_moment(&x, &[u32::MAX, u32::MAX]).is_nan());
    assert!(c.dirichlet_mean(&["1e-257".parse()?, D::ONE], 0).is_nan());
    assert!(c.dirichlet_mean(&[D::from(1_000_001), D::ONE], 0).is_nan());
    assert!(
        c.dirichlet_mean(&[format!("1.{}", "1".repeat(256)).parse()?, D::ONE], 0)
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut high = Context::new(97)?;
    assert_eq!(high.dirichlet_pdf(&x, &a), D::ONE);
    assert!(high.dirichlet_pdf(&x, &x).is_nan());
    assert_eq!(high.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn tiny_log_density_and_work_refusal() -> Test {
    let x = [D::new(5, 1), D::new(5, 1)];
    // At shape (1+d,1) and x0=1/2, log f = ln(1+d)−d ln(2).
    let d: D = format!("1.{}2", "0".repeat(81)).parse()?;
    let a = [d, D::ONE];
    let mut c = Context::new(16)?;
    assert_eq!(
        c.dirichlet_log_pdf(&x, &a),
        "6.137056388801094e-83".parse::<D>()?
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.dirichlet_pdf(&x, &a), "1.000000000000001".parse::<D>()?);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // f = (1/2) / sqrt(1/4) = 1. The guarded log path does not
    // recognize this particular exact cancellation.
    let quarter = [D::new(25, 2), D::new(75, 2)];
    assert!(
        c.dirichlet_log_pdf(&quarter, &[D::new(5, 1), D::ONE])
            .is_nan()
    );
    assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
