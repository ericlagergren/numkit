//! Embedded decimal quadrature and comparisons with analytic integrals.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal as D, KronrodStop, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn analytic_examples() -> Test {
    for (p, digits) in [(20, 12), (36, 26)] {
        let tol = D::new(1, digits);
        for (case, reference) in [
            ("polynomial", D::new(2, 1)),
            ("left", D::from(2)),
            ("right", D::from(2)),
            (
                "both",
                "3.141592653589793238462643383279502884197169399375105820974944".parse()?,
            ),
            ("log", -D::ONE),
        ] {
            let mut calls = 0;
            let r = D::gauss_kronrod(D::ZERO, D::ONE, p, &tol, 16_383, 500_000, |cx, x| {
                calls += 1;
                assert!(x > &D::ZERO && x < &D::ONE);
                assert_eq!(cx.precision(), p);
                assert_eq!(cx.status(), Status::EMPTY);
                let radicand = match case {
                    "polynomial" => {
                        let square = cx.mul(x, x);
                        return Ok(cx.mul(&square, &square));
                    }
                    "log" => return Ok(cx.ln(x)),
                    "left" => x.clone(),
                    "right" => cx.sub(&D::ONE, x),
                    _ => {
                        let right = cx.sub(&D::ONE, x);
                        cx.mul(x, &right)
                    }
                };
                let root = cx.sqrt(&radicand);
                Ok(cx.div(&D::ONE, &root))
            })?;
            let value = r.estimate.ok_or("missing estimate")?;
            let error = Context::new(64)?.sub(&value, &reference).abs();
            let estimate = r.discrepancy.ok_or("missing discrepancy")?;
            eprintln!(
                "{case} p={p} d={digits} actual={error} estimate={estimate} evaluations={calls} stop={:?}",
                r.stop
            );
            assert_eq!(calls, r.evaluations);
            assert_eq!(calls, 15 + 30 * r.splits);
            assert_eq!(r.stop, KronrodStop::Converged);
            assert!(estimate <= tol);
            assert!(r.roundoff.is_some_and(|v| v <= tol));
            assert!(error <= tol);
        }
    }
    Ok(())
}

#[test]
fn embedded_polynomial_degrees() -> Test {
    let tolerance = D::new(1, 54);
    for n in 0..=23 {
        let mut last = -D::ONE;
        let report = D::gauss_kronrod(-D::ONE, D::ONE, 64, &tolerance, 0, 15, |cx, x| {
            assert!(&last < x && x < &D::ONE);
            last = x.clone();
            let mut y = D::ONE;
            for _ in 0..n {
                y = cx.mul(&y, x);
            }
            Ok(y)
        })?;
        let mut cx = Context::new(70)?;
        let expected = if n % 2 == 0 {
            cx.div(&D::from(2), &D::from(n + 1))
        } else {
            D::ZERO
        };
        let actual = report.estimate.ok_or("no integral")?;
        assert!(cx.sub(&actual, &expected).abs() < D::new(1, 60), "n={n}");
        // Both rules integrate through degree 13 and odd powers are
        // antisymmetric. On the remaining even powers only Kronrod does.
        let both = n <= 13 || n % 2 != 0;
        assert_eq!(report.stop == KronrodStop::Converged, both, "n={n}");
        assert_eq!(report.discrepancy.is_some_and(|d| d <= tolerance), both);
        assert_eq!(report.evaluations, 15);
    }
    Ok(())
}

#[test]
fn budget_spends_only_whole_panels() -> Test {
    // A kink at the midpoint. One bisection leaves two linear pieces.
    let run = |splits, budget| {
        let mut calls = 0;
        let half = D::new(5, 1);
        let r = D::gauss_kronrod(
            D::ZERO,
            D::ONE,
            24,
            &D::new(1, 16),
            splits,
            budget,
            |cx, x| {
                calls += 1;
                assert!(cx.status().is_empty());
                cx.raise(Status::INEXACT);
                Ok(cx.sub(x, &half).abs())
            },
        )?;
        assert_eq!(calls, r.evaluations);
        assert!(calls <= budget);
        Ok::<_, ConversionError>(r)
    };
    for n in [0, 1, 14] {
        let r = run(1, n)?;
        assert_eq!(r.stop, KronrodStop::EvaluationLimit);
        assert_eq!(r.evaluations, 0);
        assert!(r.estimate.is_none() && r.discrepancy.is_none() && r.roundoff.is_none());
    }
    let first = run(0, 45)?;
    assert_eq!(first.stop, KronrodStop::SplitLimit);
    for n in [15, 30, 44] {
        let r = run(1, n)?;
        assert_eq!(r.stop, KronrodStop::EvaluationLimit);
        assert_eq!(r.estimate, first.estimate);
        assert_eq!(r.discrepancy, first.discrepancy);
        assert_eq!((r.evaluations, r.splits), (15, 0));
    }
    let r = run(1, 45)?;
    assert_eq!(r.stop, KronrodStop::Converged);
    assert_eq!(r.estimate, Some(D::new(25, 2)));
    assert_eq!((r.evaluations, r.splits), (45, 1));
    Ok(())
}

#[test]
fn reversal_zero_width_and_resolution() -> Test {
    let tol = D::new(1, 12);
    let r = D::gauss_kronrod(D::from(4), D::from(-5), 20, &tol, 1000, 30000, |cx, x| {
        assert!(*x > D::from(-5) && *x < D::from(4));
        let distance = cx.sub(&D::from(4), x);
        let root = cx.sqrt(&distance);
        Ok(cx.div(&D::ONE, &root))
    })?;
    assert_eq!(r.stop, KronrodStop::Converged);
    assert!((r.estimate.ok_or("no estimate")? + D::from(6)).abs() <= tol);
    let zero = D::gauss_kronrod(D::ONE, D::ONE, 24, &tol, 0, 0, |_, _| {
        Err(ConversionError::Invalid)
    })?;
    assert_eq!(zero.stop, KronrodStop::ZeroWidth);
    assert_eq!(zero.estimate, Some(D::ZERO));
    assert_eq!(zero.evaluations, 0);
    let cancelled = D::gauss_kronrod(-D::ONE, D::ONE, 8, &tol, 1, 15, |_, x| Ok(x.clone()))?;
    assert_eq!(cancelled.stop, KronrodStop::Resolution);
    assert_eq!(cancelled.estimate, Some(D::ZERO));
    assert!(cancelled.roundoff.is_some_and(|x| x > tol));
    let tiny = format!("1.{}1", "0".repeat(520)).parse::<D>()?;
    let r = D::gauss_kronrod(D::ONE, tiny, 24, &tol, 1, 45, |_, _| {
        Err(ConversionError::Invalid)
    })?;
    assert_eq!(r.stop, KronrodStop::Resolution);
    assert!(r.estimate.is_none());
    assert_eq!(r.evaluations, 0);
    Ok(())
}

#[test]
fn rejects_invalid_parameters_and_bad_samples() {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};

    for (p, tol, limit, reason) in [
        (0, D::ONE, 1, Range),
        (65, D::ONE, 1, Range),
        (20, D::ONE, 16384, Range),
        (20, D::ZERO, 1, Invalid),
        (20, -D::ONE, 1, Invalid),
        (20, D::NAN, 1, NonFinite),
    ] {
        let r = D::gauss_kronrod(D::ZERO, D::ONE, p, &tol, limit, 15, |_, _| Err(Inexact));
        assert_eq!(r, Err(reason));
    }
    for (out, reason) in [(Ok(D::INFINITY), NonFinite), (Err(Inexact), Inexact)] {
        let r = D::gauss_kronrod(D::ZERO, D::ONE, 20, &D::ONE, 1, 15, |_, _| out.clone());
        assert_eq!(r, Err(reason));
    }
    let r = D::gauss_kronrod(-D::INFINITY, D::ONE, 20, &D::ONE, 1, 15, |_, _| {
        Err(Inexact)
    });
    assert_eq!(r, Err(NonFinite));
}
