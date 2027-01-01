//! Nested decimal quadrature with integrable endpoint singularities.
#![cfg(feature = "special")]

use numkit::{Context, ConversionError, Decimal, Rounding, Status, TanhSinhStop};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn analytic_examples_and_node_reuse() -> Test {
    for (p, digits) in [(20, 12), (36, 26)] {
        let tolerance = Decimal::new(1, digits);
        for (case, reference) in [
            ("polynomial", Decimal::new(2, 1)),
            ("left", Decimal::from(2)),
            ("right", Decimal::from(2)),
            // Arb at 384 bits, truncated to 60 places.
            (
                "both",
                "3.141592653589793238462643383279502884197169399375105820974944".parse()?,
            ),
            ("log", -Decimal::ONE),
        ] {
            let mut nodes = Vec::new();
            let report = Decimal::tanh_sinh(
                Decimal::ZERO,
                Decimal::ONE,
                p,
                &tolerance,
                9,
                5000,
                |cx, x| {
                    assert!(x > &Decimal::ZERO && x < &Decimal::ONE);
                    assert_eq!(cx.precision(), p);
                    assert!(cx.status().is_empty());
                    nodes.push(x.clone());
                    let radicand = match case {
                        "polynomial" => {
                            let square = cx.mul(x, x);
                            return Ok(cx.mul(&square, &square));
                        }
                        "log" => return Ok(cx.ln(x)),
                        "left" => x.clone(),
                        "right" => cx.sub(&Decimal::ONE, x),
                        _ => {
                            let y = cx.sub(&Decimal::ONE, x);
                            cx.mul(x, &y)
                        }
                    };
                    let root = cx.sqrt(&radicand);
                    Ok(cx.div(&Decimal::ONE, &root))
                },
            )?;
            let estimate = report.estimate.as_ref().ok_or("missing estimate")?;
            let error = Context::new(60)?.sub(estimate, &reference).abs();
            eprintln!(
                "{case} p={p} d={digits} {estimate} error={error} n={} refinements={} stop={:?}",
                report.evaluations, report.refinements, report.stop
            );
            assert_eq!(report.stop, TanhSinhStop::Converged);
            assert!(error <= tolerance);
            assert!(report.change.is_some_and(|x| x <= tolerance));
            assert!(report.tail.is_some_and(|x| x <= tolerance));
            assert!(report.roundoff.is_some_and(|x| x <= tolerance));
            nodes.sort_by(|a, b| a.total_cmp(b));
            nodes.dedup();
            assert_eq!(nodes.len(), report.evaluations as usize);
        }
    }
    Ok(())
}

#[test]
fn reversed_translated_and_degenerate() -> Test {
    // Integrate 1/sqrt(4-x) from 4 down to -5.
    let result = Decimal::tanh_sinh(
        Decimal::from(4),
        Decimal::from(-5),
        24,
        &Decimal::new(1, 16),
        10,
        2000,
        |cx, x| {
            assert!(*x > Decimal::from(-5) && *x < Decimal::from(4));
            let distance = cx.sub(&Decimal::from(4), x);
            let root = cx.sqrt(&distance);
            Ok(cx.div(&Decimal::ONE, &root))
        },
    )?;
    assert_eq!(result.stop, TanhSinhStop::Converged);
    let estimate = result.estimate.ok_or("missing estimate")?;
    assert!(Context::new(25)?.add(&estimate, &Decimal::from(6)).abs() < Decimal::new(1, 16));
    let result = Decimal::tanh_sinh(
        Decimal::ONE,
        Decimal::ONE,
        8,
        &Decimal::ONE,
        0,
        0,
        |_, _| Err(ConversionError::Invalid),
    )?;
    assert_eq!(result.stop, TanhSinhStop::ZeroWidth);
    assert_eq!(result.estimate, Some(Decimal::ZERO));
    assert_eq!(result.evaluations, 0);
    Ok(())
}

#[test]
fn work_limits_retain_complete_grids() -> Test {
    let run = |levels, budget| {
        let mut calls = 0;
        let report = Decimal::tanh_sinh(
            Decimal::ZERO,
            Decimal::ONE,
            20,
            &Decimal::new(1, 12),
            levels,
            budget,
            |_, _| {
                calls += 1;
                Ok(Decimal::ONE)
            },
        )?;
        assert_eq!(calls, report.evaluations);
        assert!(calls <= budget && report.refinements <= levels);
        Ok::<_, ConversionError>(report)
    };
    for n in [0, 1, 2, 10] {
        let r = run(10, n)?;
        assert_eq!(r.stop, TanhSinhStop::EvaluationLimit);
        assert!(r.estimate.is_none());
        assert_eq!(r.refinements, 0);
    }
    let first = run(0, 1000)?;
    assert_eq!(first.stop, TanhSinhStop::RefinementLimit);
    assert_eq!(first.evaluations, 11);
    assert!(first.estimate.is_some() && first.change.is_none());
    // Starting a refinement requires room for all ten new samples.
    let partial = run(8, 20)?;
    assert_eq!(partial.stop, TanhSinhStop::EvaluationLimit);
    assert_eq!(partial.evaluations, 11);
    assert_eq!(partial.estimate, first.estimate);
    let next = run(1, 21)?;
    assert_eq!(next.stop, TanhSinhStop::RefinementLimit);
    assert_eq!(next.evaluations, 21);
    assert_eq!(next.refinements, 1);
    assert!(next.change.is_some());
    Ok(())
}

#[test]
fn unresolved_tails_resolution_and_cancellation() -> Test {
    let tolerance = Decimal::new(1, 12);
    // A nonintegrable endpoint. A large terminal contribution signals
    // inadequate truncation without attempting to diagnose divergence.
    let tail = Decimal::tanh_sinh(
        Decimal::ZERO,
        Decimal::ONE,
        20,
        &tolerance,
        8,
        1000,
        |cx, x| Ok(cx.div(&Decimal::ONE, x)),
    )?;
    assert_eq!(tail.stop, TanhSinhStop::Tail);
    assert!(tail.tail.is_some_and(|x| x > tolerance));
    // A small signed sum can hide large sample magnitudes.
    let cancelled = Decimal::tanh_sinh(
        -Decimal::ONE,
        Decimal::ONE,
        8,
        &tolerance,
        8,
        1000,
        |_, x| Ok(x.clone()),
    )?;
    assert_eq!(cancelled.estimate, Some(Decimal::ZERO));
    assert_eq!(cancelled.stop, TanhSinhStop::Resolution);
    assert!(cancelled.roundoff.is_some_and(|x| x > tolerance));
    let thin = Decimal::tanh_sinh(
        Decimal::ONE,
        "1.000000000000000000000000000000000001".parse()?,
        12,
        &tolerance,
        8,
        1000,
        |_, _| Err(ConversionError::Invalid),
    )?;
    assert_eq!(thin.stop, TanhSinhStop::Resolution);
    assert_eq!(thin.evaluations, 0);
    assert_eq!(thin.estimate, None);
    Ok(())
}

#[test]
fn request_and_callback_errors() {
    let run = |a, p, t| {
        Decimal::tanh_sinh(a, Decimal::ONE, p, &t, 2, 1000, |_, _| {
            Err(ConversionError::DivisionByZero)
        })
    };
    for p in [0, Context::MAX_PRECISION, usize::MAX] {
        assert_eq!(
            run(Decimal::ZERO, p, Decimal::ONE),
            Err(ConversionError::Range)
        );
    }
    for t in [Decimal::ZERO, -Decimal::ONE] {
        assert_eq!(run(Decimal::ZERO, 20, t), Err(ConversionError::Invalid));
    }
    for value in [Decimal::INFINITY, Decimal::NAN] {
        assert_eq!(
            run(value.clone(), 20, Decimal::ONE),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            run(Decimal::ZERO, 20, value.clone()),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            Decimal::tanh_sinh(
                Decimal::ZERO,
                Decimal::ONE,
                20,
                &Decimal::ONE,
                2,
                1000,
                |_, _| Ok(value.clone()),
            ),
            Err(ConversionError::NonFinite)
        );
    }
    assert_eq!(
        run(Decimal::ZERO, 20, Decimal::ONE),
        Err(ConversionError::DivisionByZero)
    );
}

#[test]
fn callback_context_is_fresh_and_errors_propagate_after_first_grid() -> Test {
    let tolerance = Decimal::new(1, 12);
    let mut calls = 0;
    let initial = Decimal::tanh_sinh(
        Decimal::ZERO,
        Decimal::ONE,
        20,
        &tolerance,
        0,
        1000,
        |_, _| Ok(Decimal::ONE),
    )?;
    assert_eq!(initial.stop, TanhSinhStop::RefinementLimit);
    let result = Decimal::tanh_sinh(
        Decimal::ZERO,
        Decimal::ONE,
        20,
        &tolerance,
        4,
        1000,
        |cx, _| {
            calls += 1;
            assert_eq!(cx.precision(), 20);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            assert_eq!(cx.status(), Status::EMPTY);
            cx.rounding = Rounding::Floor;
            cx.raise(Status::INEXACT);
            if calls == initial.evaluations + 2 {
                return Err(ConversionError::DivisionByZero);
            }
            Ok(Decimal::ONE)
        },
    );
    assert_eq!(result, Err(ConversionError::DivisionByZero));
    assert_eq!(calls, initial.evaluations + 2);
    Ok(())
}

#[test]
fn rejects_an_integral_above_the_output_range() -> Test {
    let magnitude: Decimal = "9e999999999999999999".parse()?;
    let result = Decimal::tanh_sinh(
        Decimal::ZERO,
        Decimal::from(2),
        24,
        &Decimal::ONE,
        8,
        1000,
        |_, _| Ok(magnitude.clone()),
    );
    assert_eq!(result, Err(ConversionError::Range));
    Ok(())
}
