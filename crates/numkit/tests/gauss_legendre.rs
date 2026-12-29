//! Reusable decimal Gaussian rules checked against Arb and exact moments.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal, GaussLegendre,
    GaussLegendreError::{Arithmetic, InvalidParameters, NoConvergence},
    Rational, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const REFERENCES: &str = include_str!("gauss_legendre.txt");

#[test]
fn reference_nodes_weights_and_symmetry() -> Test {
    let mut checks = 0;
    for n in [1, 2, 3, 8, 17, 32, 128, 129] {
        let p = if n >= 128 { 16 } else { 90 };
        let rule = if n > 128 {
            let rule = GaussLegendre::with_iteration_limit(n, p, u32::MAX)?;
            assert_eq!(
                rule.integrate(&-Decimal::ONE, &Decimal::ONE, |_, _| Ok(Decimal::ONE))?,
                Decimal::from(2)
            );
            for k in [2, 128, 256, 257] {
                let area =
                    rule.integrate(&-Decimal::ONE, &Decimal::ONE, |cx, x| Ok(cx.powi(x, k)))?;
                let exact = Rational::new(if k % 2 == 0 { 2 } else { 0 }, (k + 1) as u128)?;
                assert_eq!(area, exact.to_decimal(&mut Context::new(p)?), "k={k}");
            }
            rule
        } else {
            GaussLegendre::new(n, p)?
        };
        let nodes = rule.nodes_weights();
        assert_eq!(nodes.len(), n as usize);
        assert_eq!(rule.order(), nodes.len());
        assert_eq!(rule.precision(), p);
        let mut previous = -Decimal::ONE;
        for ((x, w), (y, v)) in nodes.iter().zip(nodes.iter().rev()) {
            assert!(&previous < x && x < &Decimal::ONE);
            assert!(w > &Decimal::ZERO);
            assert_eq!(x, &-y);
            assert_eq!(w, v);
            previous = x.clone();
        }
        let tolerance = Decimal::new(1, p as i32 + 5);
        for row in REFERENCES.lines() {
            let mut fields = row.split_whitespace();
            if fields.next().and_then(|s| s.parse::<u32>().ok()) != Some(n) {
                continue;
            }
            let i = fields.next().ok_or("index")?.parse::<usize>()?;
            let (x, w) = nodes.get(i).ok_or("node")?;
            for value in [x, w] {
                let reference = fields.next().ok_or("reference")?.parse::<Decimal>()?;
                assert!(
                    (value - &reference).abs() < tolerance,
                    "n={n} i={i}: {value} vs {reference}"
                );
                checks += 1;
            }
            assert_eq!(fields.next(), None);
        }
    }
    assert_eq!(checks, 152);
    Ok(())
}

#[test]
fn polynomial_moments_through_twice_the_order_minus_one() -> Test {
    for p in [1, 16, 48, 96] {
        let tolerance = Decimal::new(1, p as i32).to_rational()?;
        for n in 1..=12 {
            let rule = GaussLegendre::new(n, p)?;
            for k in 0..2 * n {
                let area = rule.integrate(&Decimal::ZERO, &Decimal::ONE, |cx, x| {
                    Ok(cx.powi(x, k as i32))
                })?;
                let exact = Rational::new(1, u128::from(k + 1))?;
                let error = area.to_rational()? - exact;
                assert!(
                    error <= tolerance && error >= -&tolerance,
                    "n={n} p={p} k={k}: {area}"
                );
            }
        }
    }
    // At degree 2n the ideal rule already has a nonzero truncation error.
    let rule = GaussLegendre::new(2, 36)?;
    let fourth = rule.integrate(&Decimal::ZERO, &Decimal::ONE, |cx, x| Ok(cx.powi(x, 4)))?;
    assert!((fourth - Decimal::new(2, 1)).abs() > Decimal::new(5, 3));
    Ok(())
}

#[test]
fn analytic_integrals_against_arb() -> Test {
    let rule = GaussLegendre::new(48, 72)?;
    let mut checks = 0;
    for row in REFERENCES.lines() {
        let mut fields = row.split_whitespace();
        let area = match fields.next() {
            Some("gaussian") => rule.integrate(&-Decimal::ONE, &Decimal::ONE, |cx, x| {
                let square = cx.mul(x, x);
                Ok(cx.exp(&-square))
            })?,
            Some("exp") => rule.integrate(&Decimal::ZERO, &Decimal::ONE, |cx, x| Ok(cx.exp(x)))?,
            Some("cos") => rule.integrate(&Decimal::ZERO, &Decimal::ONE, |cx, x| Ok(cx.cos(x)))?,
            _ => continue,
        };
        let expected = fields.next().ok_or("integral")?.parse::<Decimal>()?;
        assert!(
            (&area - &expected).abs() < Decimal::new(1, 70),
            "{area} vs {expected}"
        );
        checks += 1;
    }
    assert_eq!(checks, 3);
    Ok(())
}

#[test]
fn translated_coordinates_reversal_and_context_isolation() -> Test {
    let rule = GaussLegendre::new(9, 30)?;
    let origin = Decimal::new(1, -600);
    let end = &origin + &Decimal::ONE;
    for (lo, hi, expected) in [
        (&origin, &end, Decimal::new(5, 1)),
        (&end, &origin, Decimal::new(-5, 1)),
    ] {
        let mut last = origin.clone();
        let mut calls = 0;
        let area = rule.integrate(lo, hi, |cx, x| {
            assert!(&last < x && x < &end);
            last = x.clone();
            assert_eq!(cx.precision(), 54);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            assert_eq!(cx.status(), Status::EMPTY);
            let d = cx.sub(x, &origin);
            cx.rounding = Rounding::Down;
            cx.raise(Status::INEXACT);
            calls += 1;
            Ok(d)
        })?;
        assert_eq!(area, expected);
        assert_eq!(calls, 9);
    }
    assert_eq!(
        rule.integrate(&origin, &origin, |_, _| Err(ConversionError::Invalid))?,
        Decimal::ZERO
    );
    Ok(())
}

#[test]
fn exact_weighted_accumulation_after_large_cancellation() -> Test {
    let rule = GaussLegendre::new(3, 47)?;
    let area = rule.integrate(&-Decimal::ONE, &Decimal::ONE, |_, x| {
        Ok(if x.is_zero() {
            Decimal::ONE
        } else if x.is_sign_negative() {
            Decimal::new(-1, -1000)
        } else {
            Decimal::new(1, -1000)
        })
    })?;
    assert_eq!(
        area,
        Rational::new(8, 9)?.to_decimal(&mut Context::new(47)?)
    );
    Ok(())
}

#[test]
fn iteration_and_precision_limits() -> Test {
    for (n, p, limit) in [
        (0, 8, 32),
        (2, 0, 32),
        (2, Context::MAX_PRECISION - 23, 32),
        (2, usize::MAX, 32),
    ] {
        assert_eq!(
            GaussLegendre::with_iteration_limit(n, p, limit),
            Err(InvalidParameters)
        );
    }
    for limit in [0, 1] {
        assert_eq!(
            GaussLegendre::with_iteration_limit(4, 20, limit),
            Err(NoConvergence)
        );
    }
    // Even a maximum order must fail without reserving space for nodes.
    assert_eq!(
        GaussLegendre::with_iteration_limit(u32::MAX, Context::MAX_PRECISION - 24, 0),
        Err(NoConvergence)
    );
    let midpoint = GaussLegendre::with_iteration_limit(1, 20, 0)?;
    assert_eq!(
        midpoint.nodes_weights(),
        &[(Decimal::ZERO, Decimal::from(2))]
    );
    let high = GaussLegendre::new(2, 4097)?;
    let area = high.integrate(&Decimal::ZERO, &Decimal::ONE, |cx, x| Ok(cx.mul(x, x)))?;
    assert_eq!(
        area,
        Rational::new(1, 3)?.to_decimal(&mut Context::new(4097)?)
    );
    Ok(())
}

#[test]
fn coordinate_callback_and_arithmetic_failures() -> Test {
    let rule = GaussLegendre::new(4, 16)?;
    // A nonzero half-width can still give inexact subnormal samples.
    let end: Decimal = "1e-999999999999999999".parse()?;
    let mut calls = 0;
    assert_eq!(
        rule.integrate(&Decimal::ZERO, &end, |_, _| {
            calls += 1;
            Ok(Decimal::ONE)
        }),
        Err(Arithmetic(ConversionError::Range))
    );
    assert_eq!(calls, 0);
    let zero = Decimal::ZERO;
    let one = Decimal::ONE;
    assert_eq!(
        rule.integrate(&Decimal::INFINITY, &one, |_, _| Ok(Decimal::ZERO)),
        Err(Arithmetic(ConversionError::NonFinite))
    );
    assert_eq!(
        rule.integrate(&zero, &one, |_, _| Ok(Decimal::NAN)),
        Err(Arithmetic(ConversionError::NonFinite))
    );
    assert_eq!(
        rule.integrate(&zero, &one, |_, _| Err(ConversionError::DivisionByZero)),
        Err(Arithmetic(ConversionError::DivisionByZero))
    );
    assert_eq!(
        rule.integrate(&zero, &one, |cx, _| {
            cx.raise(Status::UNDERFLOW);
            Ok(Decimal::ZERO)
        }),
        Err(Arithmetic(ConversionError::Range))
    );
    let huge: Decimal = "9e999999999999999999".parse()?;
    assert_eq!(
        rule.integrate(&zero, &Decimal::from(2), |_, _| Ok(huge.clone())),
        Err(Arithmetic(ConversionError::Range))
    );
    Ok(())
}

#[test]
fn extreme_endpoints_avoid_full_width_overflow_and_dense_expansion() -> Test {
    let rule = GaussLegendre::new(6, 33)?;
    let huge: Decimal = "9e999999999999999999".parse()?;
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let area = rule.integrate(&-&huge, &huge, |_, _| Ok(tiny.clone()))?;
    assert_eq!(area, Decimal::from(18));
    let area = rule.integrate(&Decimal::ZERO, &Decimal::new(1, -50_000_000), |_, _| {
        Ok(Decimal::new(1, 50_000_000))
    })?;
    assert_eq!(area, Decimal::ONE);
    Ok(())
}
