//! Signed corrections, budget accounting and independent antiderivatives.

use super::{Bounds, Context, D, Error, IntegralStop, Rational, Result, point, reference};

#[test]
fn exact_through_five_and_signed_sixth_correction() -> Result {
    for k in 0..=6 {
        for sign in [-1, 1] {
            for reverse in [false, true] {
                let (a, b) = if reverse {
                    (D::ONE, D::ZERO)
                } else {
                    (D::ZERO, D::ONE)
                };
                // The integral of (k+1)x^k is 1 on [0,1]. At k=6,
                // the uncorrected rule overestimates the positive case.
                let r = D::integrate_boole(
                    a,
                    b,
                    20,
                    &D::ZERO,
                    0,
                    |cx, x| {
                        assert_eq!(cx.precision(), 20);
                        assert!(x.is_singleton());
                        if k == 0 {
                            return point(sign);
                        }
                        x.powi_with(k, cx)?.mul_with(&point(sign * (k + 1))?, cx)
                    },
                    |_, _| point(if k == 6 { sign * 5040 } else { 0 }),
                )?;
                assert_eq!(r.stop, IntegralStop::Tolerance);
                assert_eq!(r.splits, 0);
                assert_eq!(r.enclosure, point(if reverse { -sign } else { sign })?);
            }
        }
    }
    // Check x⁶ itself, with a repeating rational answer.
    for (a, b, sign) in [(D::ZERO, D::ONE, 1), (D::ONE, D::ZERO, -1)] {
        let r = D::integrate_boole(
            a,
            b,
            16,
            &D::ZERO,
            0,
            |cx, x| x.powi_with(6, cx),
            |_, _| point(720),
        )?;
        let exact = Rational::new(sign, 7)?;
        let (lo, hi) = r.enclosure.into_bounds();
        assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
    }
    Ok(())
}

#[test]
fn large_odd_terms_cancel() -> Result {
    let report = D::integrate_boole(
        -D::ONE,
        D::ONE,
        2,
        &D::ZERO,
        0,
        |cx, x| {
            *cx = Context::UNLIMITED;
            // (10²⁰⁰ + 7x)x⁵
            let factor = point(7)?.mul_add_with(x, &Bounds::singleton(D::new(1, -200))?, cx)?;
            factor.mul_with(&x.powi_with(5, cx)?, cx)
        },
        |_, _| point(5040),
    )?;
    assert_eq!(report.enclosure, point(2)?);
    Ok(())
}

#[test]
fn zero_samples_still_allow_positive_integrals() -> Result {
    // f(x) = product_{k=0..8} (x − k/8)² vanishes on both grids.
    // Each term after six differentiations has magnitude at most
    // one. There are at most 18 · 17 · ... · 13 such terms.
    let mut points = Vec::new();
    let mut panels = 0;
    let r = D::integrate_boole(
        D::ZERO,
        D::ONE,
        24,
        &D::ZERO,
        1,
        |cx, x| {
            let mut y = point(1)?;
            for k in 0..=8 {
                let node = Bounds::singleton(D::new(125 * k, 3))?;
                y = y.mul_with(&x.sub_with(&node, cx)?.square_with(cx)?, cx)?;
            }
            assert_eq!(y, point(0)?);
            assert!(!points.contains(x));
            points.push(x.clone());
            Ok(y)
        },
        |_, _| {
            panels += 1;
            let bound = D::from((13..=18).product::<i32>());
            Bounds::new(-&bound, bound)
        },
    )?;
    assert_eq!(r.stop, IntegralStop::Limit);
    assert_eq!(r.splits, 1);
    assert_eq!(points.len(), 9);
    assert_eq!(panels, 3);
    // Independently expand the product and integrate each monomial.
    let exact = Rational::new(25_881_301, 166_639_405_325_352_960)?;
    let (lo, hi) = r.enclosure.into_bounds();
    assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
    Ok(())
}

#[test]
fn adaptive_cauchy_integrals() -> Result {
    for (name, k, c) in [("quarter_pi", 1, 0), ("peak", 32, -16)] {
        let u2 = |cx: &mut Context, x: &Bounds| {
            x.mul_add_with(&point(k)?, &point(c)?, cx)?.square_with(cx)
        };
        let mut points = 0;
        let mut panels = 0;
        let tolerance = D::new(1, 8);
        let r = D::integrate_boole(
            D::ZERO,
            D::ONE,
            24,
            &tolerance,
            256,
            |cx, x| {
                points += 1;
                point(1)?.div_with(&point(1)?.add_with(&u2(cx, x)?, cx)?, cx)
            },
            |cx, x| {
                panels += 1;
                // For u=kx+c, d⁶(1/(1+u²))/dx⁶ equals
                // −720 k⁶(1−21u²+35u⁴−7u⁶)/(1+u²)⁷.
                let v = u2(cx, x)?;
                let numerator = point(-7)?
                    .mul_add_with(&v, &point(35)?, cx)?
                    .mul_add_with(&v, &point(-21)?, cx)?
                    .mul_add_with(&v, &point(1)?, cx)?;
                let scale = Bounds::singleton(D::from(-720 * i128::from(k).pow(6)))?;
                let denominator = point(1)?.add_with(&v, cx)?.powi_with(7, cx)?;
                numerator.mul_with(&scale, cx)?.div_with(&denominator, cx)
            },
        )?;
        assert_eq!(r.stop, IntegralStop::Tolerance);
        assert!(r.enclosure.encloses(reference(name)?));
        assert!(r.enclosure.width_with(&mut { Context::UNLIMITED })? <= tolerance);
        assert_eq!(points, 5 + 4 * r.splits);
        assert_eq!(panels, 1 + 2 * r.splits);
        eprintln!(
            "{name} took {} splits, {points} values and {panels} derivative calls",
            r.splits
        );
    }
    Ok(())
}

#[test]
fn pole_refines_first_and_budget_stops_keep_bounds() -> Result {
    let mut previous = None::<Bounds>;
    let offset = Bounds::singleton(D::new(1, 3))?;
    for budget in [0, 1, 2, 8, 32, 256] {
        let mut sequence = Vec::new();
        let result = D::integrate_boole(
            D::ZERO,
            D::ONE,
            24,
            &D::new(1, 7),
            budget,
            |cx, x| point(1)?.div_with(&x.add_with(&offset, cx)?, cx),
            |cx, x| {
                sequence.push(x.clone());
                point(720)?.div_with(&x.add_with(&offset, cx)?.powi_with(7, cx)?, cx)
            },
        )?;
        assert!(result.enclosure.encloses(reference("near_pole")?));
        if let Some(outer) = previous {
            assert!(outer.encloses(result.enclosure.clone()));
        }
        if budget >= 2 {
            assert_eq!(sequence.get(3), Some(&Bounds::new(D::ZERO, D::new(25, 2))?));
        }
        if budget < 8 {
            assert_eq!(result.stop, IntegralStop::Limit);
            assert_eq!(result.splits, budget);
        }
        if budget == 256 {
            assert_eq!(result.stop, IntegralStop::Tolerance);
            eprintln!("near_pole took {} splits", result.splits);
        }
        previous = Some(result.enclosure);
    }
    Ok(())
}

#[test]
fn empty_segment_bad_inputs_and_inconsistent_callbacks() -> Result {
    let reject = |_: &mut Context, _: &Bounds| Err(Error::Invalid);
    let run = |a, b, p, t| D::integrate_boole(a, b, p, &t, 1, reject, reject);
    assert_eq!(run(D::ONE, D::ONE, 1, D::ZERO)?.enclosure, point(0)?);
    assert_eq!(run(D::ONE, D::ZERO, 1, -D::ONE), Err(Error::Invalid));
    assert_eq!(run(D::ONE, D::ZERO, 1, D::NAN), Err(Error::NonFinite));
    assert_eq!(run(D::INFINITY, D::ZERO, 1, D::ZERO), Err(Error::NonFinite));
    assert_eq!(run(D::ONE, D::ZERO, 0, D::ZERO), Err(Error::Range));
    let singular = D::integrate_boole(
        -D::ONE,
        D::ONE,
        10,
        &D::ZERO,
        1,
        |cx, x| point(1)?.div_with(x, cx),
        |cx, x| point(720)?.div_with(&x.powi_with(7, cx)?, cx),
    );
    assert_eq!(singular, Err(Error::DivisionByZero));
    let inconsistent = D::integrate_boole(
        D::ZERO,
        D::ONE,
        10,
        &D::ZERO,
        1,
        |_, _| point(0),
        |_, x| {
            if x.as_bounds() == (&D::ZERO, &D::ONE) {
                Bounds::new(D::ZERO, D::ONE)
            } else {
                point(-1)
            }
        },
    );
    assert_eq!(inconsistent, Err(Error::Invalid));
    Ok(())
}
