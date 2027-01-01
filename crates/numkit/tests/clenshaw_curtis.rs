//! Independent moment-system weights, adaptive diagnostics and callback budgets.
#![cfg(feature = "special")]

use numkit::{
    ClenshawCurtisStop::{Converged, EvaluationLimit, Resolution, ZeroWidth},
    Context, ConversionError, Decimal as D, Rational, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const REFERENCES: &str = include_str!("clenshaw_curtis.txt");

#[test]
fn independent_interpolatory_weights() -> Test {
    let mut checked = 0;
    for line in REFERENCES.lines() {
        let mut row = line.split_whitespace();
        let Some(n) = row.next().and_then(|s| s.parse::<u32>().ok()) else {
            continue;
        };
        let node = row.next().ok_or("node")?.parse::<D>()?;
        let weight = row.next().ok_or("weight")?.parse::<D>()?;
        // Sample a unit vector at the matching reference node. This checks
        // the argument and recovers its weight through the public API.
        let mut hits = 0;
        let report = D::clenshaw_curtis(-D::ONE, D::ONE, 70, &D::ZERO, n + 1, |_, x| {
            if (x - &node).abs() < D::new(1, 80) {
                hits += 1;
                Ok(D::ONE)
            } else {
                Ok(D::ZERO)
            }
        })?;
        assert_eq!(hits, 1, "n={n} node={node}");
        assert_eq!(report.degree, n);
        assert_eq!(report.evaluations, n + 1);
        let w = report.estimate.ok_or("missing grid")?;
        assert!(
            (&w - &weight).abs() < D::new(1, 69),
            "n={n} node={node}: {w} vs {weight}"
        );
        checked += 1;
    }
    assert_eq!(checked, 67);
    Ok(())
}

#[test]
fn polynomial_moments_through_degree_plus_one() -> Test {
    for p in [1, 16, 48] {
        let tolerance = D::new(1, p as i32).to_rational()?;
        for n in [2, 4, 8, 16, 32] {
            for k in 0..=n + 1 {
                let report = D::clenshaw_curtis(D::ZERO, D::ONE, p, &D::ZERO, n + 1, |cx, x| {
                    // The constant polynomial is one even at the sampled origin.
                    Ok(if k == 0 { D::ONE } else { cx.powi(x, k as i32) })
                })?;
                assert_eq!(report.stop, EvaluationLimit);
                let area = report.estimate.ok_or("missing moment")?;
                let error = area.to_rational()? - Rational::new(1, u128::from(k + 1))?;
                assert!(
                    error <= tolerance && error >= -&tolerance,
                    "p={p} n={n} k={k}: {area}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn smooth_integrals_against_arb() -> Test {
    let mut checked = 0;
    for line in REFERENCES.lines() {
        let mut row = line.split_whitespace();
        let name = row.next().ok_or("name")?;
        let lo = match name {
            "exp" => D::ZERO,
            "rational" | "gaussian" => -D::ONE,
            _ => continue,
        };
        let expected = row.next().ok_or("reference")?.parse::<D>()?;
        for (p, d) in [(30, 18), (68, 55)] {
            let tol = D::new(1, d);
            let report = D::clenshaw_curtis(lo.clone(), D::ONE, p, &tol, 257, |cx, x| {
                let square = cx.mul(x, x);
                Ok(match name {
                    "exp" => cx.exp(x),
                    "rational" => {
                        let denominator = cx.add(&D::ONE, &square);
                        cx.div(&D::ONE, &denominator)
                    }
                    _ => cx.exp(&-square),
                })
            })?;
            let area = report.estimate.ok_or("missing integral")?;
            let error = (&area - &expected).abs();
            assert!(error < tol);
            let expected_stop = if name == "rational" && p == 68 {
                EvaluationLimit
            } else {
                Converged
            };
            assert_eq!(report.stop, expected_stop);
            if report.stop == Converged {
                assert!(report.change.ok_or("missing change")? <= tol);
                assert!(report.roundoff.ok_or("missing roundoff")? <= tol);
            }
            checked += 1;
        }
    }
    assert_eq!(checked, 6);
    Ok(())
}

#[test]
fn nested_nodes_are_not_resampled_and_only_complete_grids_are_started() -> Test {
    for (budget, count) in [
        (0, 0),
        (2, 0),
        (3, 3),
        (4, 3),
        (5, 5),
        (8, 5),
        (16, 9),
        (17, 17),
        (257, 257),
        (512, 257),
        (513, 513),
    ] {
        let mut seen = Vec::new();
        let report = D::clenshaw_curtis(D::from(3), D::from(-1), 26, &D::ZERO, budget, |cx, x| {
            assert_eq!(cx.status(), Status::EMPTY);
            assert_eq!(cx.precision(), 50);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            cx.rounding = Rounding::Floor;
            cx.raise(Status::INEXACT);
            assert!(!seen.contains(x));
            seen.push(x.clone());
            Ok(D::ONE)
        })?;
        assert_eq!(seen.len() as u32, count);
        assert_eq!(report.evaluations, count);
        assert_eq!(report.stop, EvaluationLimit);
        if count > 0 {
            assert!(seen.starts_with(&[D::from(-1), D::ONE, D::from(3)]));
            assert_eq!(report.estimate, Some(D::from(-4)));
            assert_eq!(report.degree, count - 1);
            assert_eq!(report.change.is_some(), count > 3);
        } else {
            assert_eq!(report.estimate, None);
            assert_eq!(report.degree, 0);
        }
    }
    Ok(())
}

#[test]
fn moment_at_degree_512() -> Test {
    let report = D::clenshaw_curtis(D::ZERO, D::ONE, 24, &D::ZERO, 513, |cx, x| {
        Ok(cx.powi(x, 512))
    })?;
    assert_eq!(report.stop, EvaluationLimit);
    assert_eq!(report.degree, 512);
    assert_eq!(report.evaluations, 513);
    assert_eq!(
        report.estimate,
        Some(Rational::new(1, 513)?.to_decimal(&mut Context::new(24)?))
    );
    Ok(())
}

#[test]
fn oscillations_can_alias_the_stopping_test() -> Test {
    // T_16 is one at every node of the first three grids.
    let t16 = |cx: &mut Context, x: &D| {
        let mut y = x.clone();
        for _ in 0..4 {
            let square = cx.mul(&y, &y);
            y = cx.fma(&D::from(2), &square, &-D::ONE);
        }
        Ok(y)
    };
    let quick = D::clenshaw_curtis(-D::ONE, D::ONE, 34, &D::new(1, 20), 65, t16)?;
    assert_eq!(quick.stop, Converged);
    assert_eq!(quick.degree, 8);
    assert_eq!(quick.estimate, Some(D::from(2)));
    let fixed = D::clenshaw_curtis(-D::ONE, D::ONE, 34, &D::ZERO, 17, t16)?;
    assert_eq!(
        fixed.estimate,
        Some(Rational::new(-2, 255)?.to_decimal(&mut Context::new(34)?))
    );
    Ok(())
}

#[test]
fn translated_intervals_resolution_and_cancellation() -> Test {
    let lo = D::new(1, -600);
    let hi = &lo + &D::ONE;
    for (a, b, area) in [(&lo, &hi, D::new(5, 1)), (&hi, &lo, D::new(-5, 1))] {
        let report = D::clenshaw_curtis(a.clone(), b.clone(), 24, &D::new(1, 16), 65, |cx, x| {
            Ok(cx.sub(x, &lo))
        })?;
        assert_eq!(report.stop, Converged);
        assert_eq!(report.estimate, Some(area));
    }
    let report = D::clenshaw_curtis(-D::ONE, D::ONE, 8, &D::new(1, 15), 33, |_, x| Ok(x.clone()))?;
    assert_eq!(report.stop, Resolution);
    assert_eq!(report.estimate, Some(D::ZERO));
    assert!(report.roundoff.ok_or("noise")? > D::new(1, 15));
    let report = D::clenshaw_curtis(-D::ONE, D::ONE, 32, &D::ZERO, 3, |_, x| {
        Ok(if x.is_zero() {
            D::ONE
        } else if x.is_sign_negative() {
            D::new(-1, -1000)
        } else {
            D::new(1, -1000)
        })
    })?;
    assert_eq!(
        report.estimate,
        Some(Rational::new(4, 3)?.to_decimal(&mut Context::new(32)?))
    );
    Ok(())
}

#[test]
fn zero_width_and_failures() -> Test {
    let report = D::clenshaw_curtis(D::ONE, D::ONE, 12, &D::ZERO, 0, |_, _| {
        Err(ConversionError::Invalid)
    })?;
    assert_eq!(report.stop, ZeroWidth);
    assert_eq!(report.estimate, Some(D::ZERO));
    assert_eq!(report.evaluations, 0);
    for (x, p, t, e) in [
        (D::NAN, 8, D::ZERO, ConversionError::NonFinite),
        (D::ZERO, 8, D::INFINITY, ConversionError::NonFinite),
        (D::ZERO, 8, -D::ONE, ConversionError::Invalid),
        (D::ZERO, 0, D::ZERO, ConversionError::Range),
        (
            D::ZERO,
            Context::MAX_PRECISION - 23,
            D::ZERO,
            ConversionError::Range,
        ),
        (D::ZERO, usize::MAX, D::ZERO, ConversionError::Range),
    ] {
        assert_eq!(
            D::clenshaw_curtis(x, D::ONE, p, &t, 9, |_, _| Ok(D::ONE)),
            Err(e)
        );
    }
    let mut calls = 0;
    let error = D::clenshaw_curtis(D::ZERO, D::ONE, 20, &D::ZERO, 9, |_, x| {
        calls += 1;
        assert!(x.is_zero());
        Err(ConversionError::DivisionByZero)
    });
    assert_eq!(error, Err(ConversionError::DivisionByZero));
    assert_eq!(calls, 1);
    assert_eq!(
        D::clenshaw_curtis(D::ZERO, D::ONE, 20, &D::ZERO, 9, |_, _| Ok(D::NAN)),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        D::clenshaw_curtis(D::ZERO, D::ONE, 20, &D::ZERO, 9, |cx, _| {
            cx.raise(Status::UNDERFLOW);
            Ok(D::ZERO)
        }),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn high_precision_and_output_range() -> Test {
    let report = D::clenshaw_curtis(D::ZERO, D::ONE, 4097, &D::ZERO, 5, |cx, x| Ok(cx.mul(x, x)))?;
    assert_eq!(
        report.estimate,
        Some(Rational::new(1, 3)?.to_decimal(&mut Context::new(4097)?))
    );
    let huge: D = "9e999999999999999999".parse()?;
    assert_eq!(
        D::clenshaw_curtis(
            D::ZERO,
            D::from(2),
            16,
            &D::ZERO,
            5,
            |_, _| Ok(huge.clone())
        ),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn representable_integral_over_a_span_above_the_exponent_limit() -> Test {
    let edge: D = "6e999999999999999999".parse()?;
    let inverse_scale: D = "1e-999999999999999999".parse()?;
    // The width itself is out of range. Scaling the integrand leaves an area of 12.
    let report = D::clenshaw_curtis(-&edge, edge.clone(), 24, &D::new(1, 10), 9, |_, x| {
        assert!(x >= &-&edge && x <= &edge);
        Ok(inverse_scale.clone())
    })?;
    assert_eq!(report.stop, Converged);
    assert_eq!(report.estimate, Some(D::from(12)));
    assert_eq!(report.evaluations, 9);
    Ok(())
}

#[test]
fn arithmetic_failure_at_a_new_node_stops_refinement() -> Test {
    let mut seen = Vec::new();
    let result = D::clenshaw_curtis(-D::ONE, D::ONE, 24, &D::ZERO, 9, |cx, x| {
        seen.push(x.clone());
        // The endpoint and midpoint samples succeed. The first new interior
        // node cannot be evaluated by this integrand.
        if !x.is_zero() && x.abs() != D::ONE {
            let _ = cx.div(&D::ONE, &D::ZERO);
        }
        Ok(D::ONE)
    });
    assert_eq!(result, Err(ConversionError::Range));
    assert_eq!(seen.len(), 4);
    assert_eq!(seen[..3], [-D::ONE, D::ZERO, D::ONE]);
    assert!(seen[3] > -D::ONE && seen[3] < D::ZERO);
    Ok(())
}
