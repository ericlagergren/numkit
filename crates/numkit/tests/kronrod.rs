//! Embedded decimal quadrature and comparisons with analytic integrals.
#![cfg(feature = "solve")]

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
    Ok(())
}

#[test]
fn translated_intervals_and_wide_spans() -> Test {
    let origin = D::new(1, -600);
    let end = &origin + &D::ONE;
    for (lo, hi, expected) in [
        (&origin, &end, D::new(5, 1)),
        (&end, &origin, D::new(-5, 1)),
    ] {
        let mut last = origin.clone();
        let r = D::gauss_kronrod(
            lo.clone(),
            hi.clone(),
            24,
            &D::new(1, 16),
            0,
            15,
            |cx, x| {
                assert!(&last < x && x < &end);
                last = x.clone();
                Ok(cx.sub(x, &origin))
            },
        )?;
        assert_eq!(r.stop, KronrodStop::Converged);
        assert_eq!(r.estimate, Some(expected));
    }

    // Previously rejected by the 512-digit coordinate cap.
    let tiny_hi = format!("1.{}1", "0".repeat(520)).parse::<D>()?;
    let r = D::gauss_kronrod(D::ONE, tiny_hi, 24, &D::new(1, 535), 0, 15, |cx, x| {
        Ok(cx.sub(x, &D::ONE))
    })?;
    assert_eq!(r.stop, KronrodStop::Converged);
    assert_eq!(r.estimate, Some("5e-1043".parse::<D>()?));

    // Full width exceeds MAX_EXPONENT, while half-width and integral fit.
    let edge: D = "6e999999999999999999".parse()?;
    let inverse_scale: D = "1e-999999999999999999".parse()?;
    let r = D::gauss_kronrod(-&edge, edge.clone(), 24, &D::new(1, 12), 0, 15, |_, x| {
        assert!(x > &-&edge && x < &edge);
        Ok(inverse_scale.clone())
    })?;
    assert_eq!(r.stop, KronrodStop::Converged);
    assert_eq!(r.estimate, Some(D::from(12)));
    Ok(())
}

#[test]
fn high_precision_polynomial_degrees() -> Test {
    for (p, tol_digits) in [(65_usize, 55_i32), (100, 88), (200, 188)] {
        let tolerance = D::new(1, tol_digits);
        let check_tol = D::new(1, p as i32 - 4);
        let mut check_cx = Context::new(p + 16)?;
        for n in 0..=23 {
            let mut last = -D::ONE;
            let report = D::gauss_kronrod(-D::ONE, D::ONE, p, &tolerance, 0, 15, |cx, x| {
                assert!(&last < x && x < &D::ONE);
                assert_eq!(cx.precision(), p);
                last = x.clone();
                Ok(if n == 0 { D::ONE } else { cx.powi(x, n) })
            })?;
            let expected = if n % 2 == 0 {
                check_cx.div(&D::from(2), &D::from(n + 1))
            } else {
                D::ZERO
            };
            let actual = report.estimate.ok_or("no integral")?;
            assert!(
                check_cx.sub(&actual, &expected).abs() < check_tol,
                "p={p} n={n}"
            );
            let both = n <= 13 || n % 2 != 0;
            assert_eq!(report.stop == KronrodStop::Converged, both, "p={p} n={n}");
            assert_eq!(
                report.discrepancy.is_some_and(|d| d <= tolerance),
                both,
                "p={p} n={n}"
            );
            assert_eq!(report.evaluations, 15);
        }
    }

    // 500-digit single-panel exactness on x^2 over [0, 1].
    let report = D::gauss_kronrod(D::ZERO, D::ONE, 500, &D::new(1, 480), 0, 15, |cx, x| {
        Ok(cx.mul(x, x))
    })?;
    assert_eq!(report.stop, KronrodStop::Converged);
    let expected = Context::new(500)?.div(&D::ONE, &D::from(3));
    assert_eq!(report.estimate, Some(expected));
    Ok(())
}

#[test]
fn high_precision_analytic_integrals() -> Test {
    // G7 has order 14, so verifying 88–188 significant digits of adaptive
    // convergence uses short shifted intervals [1, 1 + L] where adaptive
    // bisection converges cleanly in a modest number of splits.
    let cases = [
        (
            100_usize,
            D::new(1, 4),
            D::new(1, 92),
            "0.000271841774708105116572858928304768615246357851394801674813480475519063340489428545751342230586806693285310819521416709819279024440348436647176999678308545072564226741548249312084866709106368438650191426982128603765174219124659",
            "0.0000499975000833333330833541657738095272814335459505771404866268277729226717100799404104971728615880921524364528474783113201881104304011759494815747393048963908520226678867171877364357770856802635479511134446764813382727013536132",
        ),
        (
            200_usize,
            D::new(1, 11),
            D::new(1, 199),
            "2.71828182847263664450262800222660503246300926366667664719437266150094323705186754419206218920985228728775669988830653134961334581800498152120645571950919357657191925819590807188491656979187360455022732200138953022701788413855e-11",
            "4.99999999997500000000008333333333333333333333083333333335416666666657738095238095238095238442460317457192460317474522005772005772005771404810467316047667610141568500943500943500944649840559756179660821256336878313465000771500e-12",
        ),
    ];

    let mut diff_cx = Context::new(225)?;
    for (p, width, tol, exp_ref, atan_ref) in cases {
        let hi = &D::ONE + &width;
        let exp_expected: D = exp_ref.parse()?;
        let atan_expected: D = atan_ref.parse()?;

        let exp_report = D::gauss_kronrod(D::ONE, hi.clone(), p, &tol, 256, 7_695, |cx, x| {
            Ok(cx.exp(x))
        })?;
        assert_eq!(exp_report.stop, KronrodStop::Converged, "exp p={p}");
        assert!(exp_report.splits > 0, "exp p={p} should adaptively split");
        let exp_val = exp_report.estimate.ok_or("missing exp estimate")?;
        assert!(
            diff_cx.sub(&exp_val, &exp_expected).abs() <= tol,
            "exp p={p}"
        );

        let atan_report = D::gauss_kronrod(D::ONE, hi, p, &tol, 256, 7_695, |cx, x| {
            let sq = cx.mul(x, x);
            let denom = cx.add(&D::ONE, &sq);
            Ok(cx.div(&D::ONE, &denom))
        })?;
        assert_eq!(atan_report.stop, KronrodStop::Converged, "atan p={p}");
        assert!(atan_report.splits > 0, "atan p={p} should adaptively split");
        let atan_val = atan_report.estimate.ok_or("missing atan estimate")?;
        assert!(
            diff_cx.sub(&atan_val, &atan_expected).abs() <= tol,
            "atan p={p}"
        );
    }
    Ok(())
}

#[test]
fn splits_beyond_old_limit() -> Test {
    // Unbounded u32 budgets are accepted and do not force extra work on smooth integrands.
    let smooth = D::gauss_kronrod(
        D::ZERO,
        D::ONE,
        24,
        &D::new(1, 16),
        u32::MAX,
        u32::MAX,
        |cx, x| Ok(cx.mul(x, x)),
    )?;
    assert_eq!(smooth.stop, KronrodStop::Converged);
    assert_eq!(smooth.splits, 0);
    assert_eq!(smooth.evaluations, 15);

    // Execute 16,384 completed bisections (past the old 16,383 split cap)
    // on a high-frequency square wave of period 2e-5 whose mean is 1/2.
    let period = D::new(2, 5);
    let half_period = D::new(1, 5);
    let target_splits = 16_384_u32;
    let budget = 15 + 30 * target_splits;
    let report = D::gauss_kronrod(
        D::ZERO,
        D::ONE,
        12,
        &D::new(1, 10),
        target_splits,
        budget,
        |cx, x| {
            Ok(if cx.rem(x, &period) < half_period {
                D::ONE
            } else {
                D::ZERO
            })
        },
    )?;
    assert_eq!(report.stop, KronrodStop::SplitLimit);
    assert_eq!(report.splits, target_splits);
    assert_eq!(report.evaluations, budget);
    let estimate = report.estimate.ok_or("missing split-limit estimate")?;
    assert!((estimate - D::new(5, 1)).abs() < D::new(5, 2));
    Ok(())
}

#[test]
fn rejects_invalid_parameters_and_bad_samples() -> Test {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};

    for (p, tol, limit, reason) in [
        (0, D::ONE, 1, Range),
        (Context::MAX_PRECISION - 23, D::ONE, 1, Range),
        (usize::MAX, D::ONE, 1, Range),
        (20, D::ZERO, 1, Invalid),
        (20, -D::ONE, 1, Invalid),
        (20, D::NAN, 1, NonFinite),
    ] {
        let r = D::gauss_kronrod(D::ZERO, D::ONE, p, &tol, limit, 15, |_, _| Err(Inexact));
        assert_eq!(r, Err(reason));
    }
    let zero_at_max = D::gauss_kronrod(
        D::ONE,
        D::ONE,
        Context::MAX_PRECISION - 24,
        &D::ONE,
        u32::MAX,
        u32::MAX,
        |_, _| Err(Inexact),
    )?;
    assert_eq!(zero_at_max.stop, KronrodStop::ZeroWidth);
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        D::gauss_kronrod(
            D::ZERO,
            D::ONE,
            Context::MAX_PRECISION - 24,
            &D::ONE,
            0,
            15,
            |_, _| Err(Inexact),
        ),
        Err(Range)
    );
    for (out, reason) in [(Ok(D::INFINITY), NonFinite), (Err(Inexact), Inexact)] {
        let r = D::gauss_kronrod(D::ZERO, D::ONE, 20, &D::ONE, 1, 15, |_, _| out.clone());
        assert_eq!(r, Err(reason));
    }
    let r = D::gauss_kronrod(-D::INFINITY, D::ONE, 20, &D::ONE, 1, 15, |_, _| {
        Err(Inexact)
    });
    assert_eq!(r, Err(NonFinite));
    Ok(())
}
