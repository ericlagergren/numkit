//! Verified finite-box integration and adaptive panel selection.
use numkit::{
    Context, ConversionError, Decimal as D, MAX_EXPONENT, Rounding, Status,
    real::{
        Bounds, RealError,
        cubature::{self, Stop, integrate},
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(n: i32) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(D::from(n))?)
}

fn span(a: i32, b: i32) -> Result<Bounds, RealError> {
    Ok(Bounds::new(D::from(a), D::from(b))?)
}

#[test]
fn exact_affine_ranges_and_tie_order() -> Test {
    // x+y on [0,2] × [0,1]. At four panels the total interval is
    // [1.5,4.5]. Both ties at the first split go to the first axis
    // and then the earlier box.
    let mut calls = Vec::new();
    let r = integrate(
        &[D::ZERO, D::ZERO],
        &[D::from(2), D::ONE],
        16,
        &D::from(3),
        8,
        |[x, y], mut cx| {
            assert_eq!(cx.status(), Status::EMPTY);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            assert_eq!(cx.precision(), 16);
            calls.push((x.clone(), y.clone()));
            cx.rounding = Rounding::Floor;
            cx.raise(Status::INEXACT);
            Ok(x.add_with(y, &mut cx)?)
        },
    )?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Target, 4, 7));
    assert_eq!(calls.len(), r.evaluations);
    assert_eq!(calls[1], (span(0, 1)?, span(0, 1)?));
    assert_eq!(calls[2], (span(1, 2)?, span(0, 1)?));
    assert_eq!(calls[3], (span(0, 1)?, Bounds::new(D::ZERO, D::new(5, 1))?));
    assert_eq!(r.bounds, Bounds::new(D::new(15, 1), D::new(45, 1))?);
    Ok(())
}

#[test]
fn reversing_an_odd_number_of_axes_changes_sign() -> Test {
    // Integral of x+2y over [-1,2] × [1,5] is 78.
    let mut base = None;
    for (lo, hi, reverse) in [
        ([-1, 1], [2, 5], false),
        ([-1, 5], [2, 1], true),
        ([2, 1], [-1, 5], true),
        ([2, 5], [-1, 1], false),
    ] {
        let r = integrate(
            &lo.map(D::from),
            &hi.map(D::from),
            24,
            &D::ZERO,
            24,
            |[x, y], mut cx| Ok(y.mul_add_with(&point(2)?, x, &mut cx)?),
        )?;
        assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Budget, 24, 47));
        let bounds = if reverse {
            r.bounds.try_neg()?
        } else {
            r.bounds
        };
        assert!(bounds.contains(D::from(78)));
        assert_eq!(*base.get_or_insert_with(|| bounds.clone()), bounds);
    }
    let from = core::array::from_fn(|_| D::from(-1));
    let to = [0, 1, 2, 3, 4, 5, 6, 7].map(D::from);
    let r = integrate(&from, &to, 16, &D::ZERO, 1, |_, _| point(-2))?;
    assert_eq!(
        (r.stop, r.evaluations, r.bounds),
        (Stop::Target, 1, point(-80640)?)
    );
    Ok(())
}

#[test]
fn polynomial_enclosures_nest_at_each_budget() -> Test {
    // The three analytic integrals are 9, 27/4 and 27/2.
    let mut best = span(-1000, 1000)?;
    for panels in 1..=18 {
        let r = integrate(
            &[D::from(-1), D::ZERO],
            &[D::from(2), D::from(3)],
            20,
            &D::ZERO,
            panels,
            |[x, y], mut cx| {
                let xx = x.square_with(&mut cx)?;
                let xx_xy = x.mul_add_with(y, &xx, &mut cx)?;
                Ok(xx_xy.add_with(y, &mut cx)?)
            },
        )?;
        assert!(r.bounds.contains(D::new(2925, 2)));
        assert!(best.encloses(r.bounds.clone()));
        assert_eq!(
            (r.stop, r.panels, r.evaluations),
            (Stop::Budget, panels, 2 * panels - 1)
        );
        best = r.bounds;
    }
    Ok(())
}

#[test]
fn discontinuity_and_loose_child_ranges() -> Test {
    // Closed boxes containing points on both sides of the jump must
    // include both values. At t=0 the value is one.
    let r = integrate(&[-D::ONE], &[D::ONE], 12, &D::new(125, 3), 10, |[t], _| {
        let (lo, hi) = t.as_bounds();
        if *hi < D::ZERO {
            point(0)
        } else if *lo >= D::ZERO {
            point(1)
        } else {
            span(0, 1)
        }
    })?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Target, 5, 9));
    assert_eq!(r.bounds, Bounds::new(D::ONE, D::new(1125, 3))?);
    let r = integrate(&[D::ZERO], &[D::ONE], 12, &D::ZERO, 3, |[x], _| {
        if x.contains(D::ZERO) && x.contains(D::ONE) {
            span(0, 1)
        } else {
            span(-5, 5)
        }
    })?;
    assert_eq!(r.bounds, span(0, 1)?);
    Ok(())
}

#[test]
fn range_rule_matches_one_dimensional_reference() -> Test {
    let domain = span(0, 1)?;
    let mut cx = Context::new(32)?;
    for panels in [1, 2, 5, 11, 24] {
        let baseline = domain.integrate_range(&D::ZERO, panels - 1, |x| x.square_with(&mut cx))?;
        let r = integrate(
            &[D::ZERO],
            &[D::ONE],
            32,
            &D::ZERO,
            panels as usize,
            |[x], mut cx| Ok(x.square_with(&mut cx)?),
        )?;
        assert_eq!(r.bounds, baseline.enclosure);
        assert!(r.bounds.mul_with(&point(3)?, &mut cx)?.contains(D::ONE));
    }
    Ok(())
}

#[test]
fn lower_and_upper_volume_bounds_are_both_needed() -> Test {
    // This true length rounds upward to one even with 16 guard digits.
    let almost = D::ONE - D::new(1, 50);
    for sign in [-1, 1] {
        let r = integrate(
            &[D::ZERO],
            core::array::from_ref(&almost),
            3,
            &D::ZERO,
            1,
            |_, _| point(sign),
        )?;
        assert!(r.bounds.contains(D::from(sign) * &almost));
        assert_eq!(r.stop, Stop::Budget);
        assert!(!r.bounds.is_singleton());
    }
    Ok(())
}

#[test]
fn rounded_output_controls_target_and_unsplittable_axes() -> Test {
    let run = |target| {
        integrate(&[D::ZERO], &[D::ONE], 2, &target, 3, |_, _| {
            Ok(Bounds::singleton(D::new(1234, 3))?)
        })
    };
    let r = run(D::new(99, 3))?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Stalled, 1, 1));
    assert_eq!(r.bounds, Bounds::new(D::new(12, 1), D::new(13, 1))?);
    assert_eq!(run(D::new(1, 1))?.stop, Stop::Target);
    // The first axis lacks an interior midpoint at p=1. Still split y.
    let r = integrate(
        &[D::new(11, 1), D::ZERO],
        &[D::new(12, 1), D::ONE],
        1,
        &D::ZERO,
        2,
        |[a, b], _| {
            assert_eq!(*a, Bounds::new(D::new(11, 1), D::new(12, 1))?);
            Ok(b.clone())
        },
    )?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Budget, 2, 3));
    let r = integrate(
        &[D::new(11, 1)],
        &[D::new(12, 1)],
        1,
        &D::ZERO,
        2,
        |[a], _| Ok(a.clone()),
    )?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Stalled, 1, 1));
    Ok(())
}

#[test]
fn inconsistent_boxes_and_late_errors_abort() -> Test {
    let run = |images: &[Bounds]| {
        let mut calls = images.iter();
        integrate(
            &[D::ZERO, D::ZERO],
            &[D::ONE, D::ONE],
            8,
            &D::ZERO,
            4,
            |_, _| calls.next().cloned().ok_or(RealError::Unresolved),
        )
    };
    let wide = span(0, 2)?;
    assert_eq!(run(&[wide.clone(), point(3)?]), Err(RealError::Domain));
    assert_eq!(
        run(&[wide.clone(), point(1)?, point(2)?]),
        Err(RealError::Domain)
    );
    // The bottom-left and top-right grandchildren meet at one corner.
    // Their conflicting images would pass a parent-only check.
    assert_eq!(
        run(&[
            wide.clone(),
            wide.clone(),
            wide.clone(),
            point(0)?,
            wide.clone(),
            wide.clone(),
            point(2)?
        ]),
        Err(RealError::Domain)
    );
    assert_eq!(run(&[wide.clone(), wide]), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn zero_volume_preflight_and_checked_limits() -> Test {
    let huge: D = format!("1e{MAX_EXPONENT}").parse()?;
    let r = integrate(
        &[D::ZERO, D::ZERO, D::ZERO],
        &[huge.clone(), huge.clone(), -D::ZERO],
        8,
        &D::ZERO,
        1,
        |_, _| Err(RealError::Domain),
    )?;
    assert_eq!(
        (r.stop, r.panels, r.evaluations, r.bounds),
        (Stop::Target, 0, 0, point(0)?)
    );
    let result = integrate(
        &[D::ZERO, D::ZERO],
        &[huge.clone(), huge],
        8,
        &D::ZERO,
        1,
        |_, _| point(1),
    );
    assert_eq!(result, Err(RealError::Arithmetic(ConversionError::Range)));
    let run = |p, budget, target| {
        integrate(&[D::ZERO], &[D::ONE], p, &target, budget, |_, _| {
            Err(RealError::Unresolved)
        })
    };
    for (p, budget) in [
        (0, 1),
        (cubature::MAX_PRECISION + 1, 1),
        (8, 0),
        (8, cubature::MAX_PANELS + 1),
    ] {
        assert_eq!(run(p, budget, D::ZERO), Err(RealError::Limit));
    }
    for t in [D::NAN, D::INFINITY, -D::ONE] {
        assert_eq!(run(8, 1, t), Err(RealError::Domain));
    }
    let giant: D = "3".repeat(4097).parse()?;
    let image = Bounds::singleton(giant.clone())?;
    let r = integrate(&[D::ZERO], &[D::ONE], 4097, &giant, 1, |_, _| {
        Ok(image.clone())
    })?;
    assert_eq!(r.bounds, image);
    assert_eq!(
        integrate(&[], &[], 8, &D::ZERO, 1, |_, _| point(1)),
        Err(RealError::Limit)
    );
    Ok(())
}

#[test]
fn panel_count_and_work_above_256() -> Test {
    let mut calls = 0;
    let r = integrate(&[D::ZERO], &[D::ONE], 512, &D::ZERO, 257, |_, _| {
        calls += 1;
        span(-1, 1)
    })?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Budget, 257, 513));
    assert_eq!(r.evaluations, calls);
    assert_eq!(r.bounds, span(-1, 1)?);
    Ok(())
}

#[test]
fn nine_and_larger_coordinate_boxes_integrate_and_subdivide() -> Test {
    // 9 axes: integrate Σ xᵢ over [0, 1]^9. Exact integral is 9/2 = 4.5.
    // Initial range on [0, 1]^9 is [0, 9] (width 9). Target 6 is reached via subdivision.
    let from9 = [const { D::ZERO }; 9];
    let to9 = [const { D::ONE }; 9];
    let integrand9 = |xs: &[Bounds; 9], mut cx: Context| -> Result<Bounds, RealError> {
        let mut sum = point(0)?;
        for x in xs {
            sum = sum.add_with(x, &mut cx)?;
        }
        Ok(sum)
    };
    let r9_budget = integrate(&from9, &to9, 16, &D::ZERO, 4, integrand9)?;
    assert_eq!((r9_budget.stop, r9_budget.panels), (Stop::Budget, 4));
    assert!(r9_budget.bounds.contains(D::new(45, 1)));

    let r9 = integrate(&from9, &to9, 16, &D::from(6), 64, integrand9)?;
    assert_eq!(r9.stop, Stop::Target);
    assert!(r9.bounds.contains(D::new(45, 1)));
    assert!(r9.bounds.width_with(&mut Context::new(16)?)? <= D::from(6));

    // Reversing one axis negates the 9D integral.
    let mut to9_rev = to9;
    to9_rev[8] = D::ZERO;
    let mut from9_rev = from9;
    from9_rev[8] = D::ONE;
    let r9_rev = integrate(&from9_rev, &to9_rev, 16, &D::from(6), 64, integrand9)?;
    assert_eq!(r9_rev.bounds, r9.bounds.try_neg()?);

    // 12 axes: constant integrand 3 over [0, 2] × [0, 1]^11 has exact integral 6.
    let from12 = [const { D::ZERO }; 12];
    let to12 = core::array::from_fn(|i| if i == 0 { D::from(2) } else { D::ONE });
    let r12 = integrate(&from12, &to12, 16, &D::ZERO, 1, |_, _| point(3))?;
    assert_eq!(
        (r12.stop, r12.panels, r12.evaluations, r12.bounds),
        (Stop::Target, 1, 1, point(6)?)
    );
    Ok(())
}
