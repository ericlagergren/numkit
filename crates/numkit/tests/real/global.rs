//! Feasible probes and global lower bounds across closed box partitions.
use numkit::{
    Context, ConversionError, Decimal as D, MAX_EXPONENT, Rounding, Status,
    real::{
        Bounds, RealError,
        global::{Stop, minimize},
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}

#[test]
fn two_dimensional_quadratic_keeps_bounds_through_pruning() -> Test {
    let domain = [span(-1, 3)?, span(-2, 4)?];
    let value = |x: &Bounds, y: &Bounds, mut cx: Context| -> Result<Bounds, RealError> {
        let offset = point(D::new(5, 1))?;
        let x = x.add_with(&offset, &mut cx)?.square_with(&mut cx)?;
        let y = y.add_with(&offset, &mut cx)?.square_with(&mut cx)?;
        Ok(x.add_with(&y, &mut cx)?)
    };
    let mut prior = span(-1, 100)?;
    for budget in 0..=4 {
        let (mut ranges, mut samples) = (0, 0);
        let r = minimize(
            &domain,
            24,
            &D::ZERO,
            budget,
            |[x, y], mut cx| {
                assert_eq!(cx.status(), Status::EMPTY);
                assert_eq!(cx.precision(), 24);
                cx.raise(Status::INEXACT);
                ranges += 1;
                value(x, y, cx)
            },
            |[x, y], mut cx| {
                assert_eq!(cx.status(), Status::EMPTY);
                assert_eq!(cx.rounding, Rounding::HalfEven);
                cx.rounding = Rounding::Floor;
                samples += 1;
                value(&point(x.clone())?, &point(y.clone())?, cx)
            },
        )?;
        assert_eq!((r.box_evaluations, r.point_evaluations), (ranges, samples));
        assert_eq!(r.splits, budget.min(3));
        assert_eq!((ranges, samples), (2 * r.splits + 1, 2 * r.splits + 3));
        // After one cut the right lower bound 2.25 still beats
        // the incumbent upper 2.5. The second cut lowers it to 0.25.
        assert_eq!(r.pruned, if budget == 1 { 0 } else { r.splits });
        assert!(prior.encloses(r.minimum.clone()));
        assert!(r.minimum.contains(D::ZERO));
        assert_eq!(r.minimum.as_bounds().1, r.value.as_bounds().1);
        let [x, y] = r.point;
        assert_eq!(
            r.value,
            value(&point(x.clone())?, &point(y.clone())?, Context::new(36)?)?
        );
        if budget >= 3 {
            assert_eq!((r.stop, r.gap), (Stop::Target, D::ZERO));
            assert_eq!([x, y], [D::new(-5, 1), D::new(-5, 1)]);
        } else {
            assert_eq!(r.stop, Stop::Budget);
        }
        prior = r.minimum;
    }
    Ok(())
}

#[test]
fn multiwell_equal_minima_preserve_first_point() -> Test {
    let f = |x: &Bounds, mut cx: Context| -> Result<Bounds, RealError> {
        let a = x.square_with(&mut cx)?.sub_with(&point(1)?, &mut cx)?;
        Ok(a.square_with(&mut cx)?)
    };
    let r = minimize(
        &[span(-2, 2)?],
        16,
        &D::ZERO,
        8,
        |[x], cx| f(x, cx),
        |[x], cx| f(&point(x.clone())?, cx),
    )?;
    assert_eq!((r.stop, r.splits, r.pruned), (Stop::Target, 1, 0));
    assert_eq!(
        (r.point, r.minimum, r.value),
        ([-D::ONE], point(0)?, point(0)?)
    );
    Ok(())
}

#[test]
fn ties_keep_the_corresponding_value_after_child_refinement() -> Test {
    // f(x)=x, deliberately loose point upper endpoints. A left
    // child narrows both the center and the initially sampled zero.
    for (budget, upper) in [(0, D::ONE), (1, D::new(5, 1))] {
        let r = minimize(
            &[span(0, 1)?],
            8,
            &D::ZERO,
            budget,
            |[x], _| Ok(x.clone()),
            |[x], _| span(x.clone(), 1),
        )?;
        assert_eq!(r.stop, Stop::Budget);
        assert_eq!(r.point, [D::new(5, 1)]);
        assert_eq!(r.value, span(D::new(5, 1), upper.clone())?);
        assert_eq!(r.minimum, span(0, upper)?);
    }
    Ok(())
}

#[test]
fn constrained_mixed_corner_and_unattained_infimum() -> Test {
    // Opposite root corners miss (0,4), the minimizer of x−y.
    let target = D::new(1, 3);
    let r = minimize(
        &[span(0, 2)?, span(0, 4)?],
        24,
        &target,
        32,
        |[x, y], mut cx| Ok(x.sub_with(y, &mut cx)?),
        |[x, y], _| point(x - y),
    )?;
    assert_eq!(r.stop, Stop::Target);
    assert_eq!(*r.minimum.as_bounds().0, D::from(-4));
    assert!(r.gap <= target);
    assert!(r.value.contains(&r.point[0] - &r.point[1]));
    // f(0)=1 and f(x)=x elsewhere. Zero is an unattained infimum.
    let r = minimize(
        &[span(0, 1)?],
        16,
        &D::new(125, 3),
        8,
        |[x], _| {
            if x.contains_zero() {
                span(0, 1)
            } else {
                Ok(x.clone())
            }
        },
        |[x], _| {
            if x.is_zero() {
                point(1)
            } else {
                point(x.clone())
            }
        },
    )?;
    assert_eq!(
        (r.stop, r.splits, r.point),
        (Stop::Target, 2, [D::new(125, 3)])
    );
    assert_eq!(r.minimum, span(0, D::new(125, 3))?);
    Ok(())
}

#[test]
fn fixed_axes_and_singleton_domains() -> Test {
    let fixed = D::new(123456789, 7);
    let r = minimize(
        &[point(fixed.clone())?, span(0, 2)?],
        2,
        &D::ZERO,
        2,
        |[_, y], mut cx| {
            Ok(y.sub_with(&point(D::new(5, 1))?, &mut cx)?
                .square_with(&mut cx)?)
        },
        |[x, y], _| {
            assert_eq!(x, &fixed);
            let d = y - D::new(5, 1);
            point(&d * &d)
        },
    )?;
    assert_eq!(r.point, [fixed.clone(), D::new(5, 1)]);
    assert_eq!(r.stop, Stop::Target);
    let r = minimize(
        &[point(fixed.clone())?],
        2,
        &D::ZERO,
        1,
        |_, _| span(-20, 20),
        |[x], _| point(x.clone()),
    )?;
    assert_eq!(
        (r.stop, r.point_evaluations, r.box_evaluations),
        (Stop::Target, 1, 1)
    );
    assert_eq!(r.minimum, point(fixed)?);
    Ok(())
}

#[test]
fn stalled_leaves_still_contribute_the_global_lower_bound() -> Test {
    // At p=2 the first cut of [9.8,11] is at 10. The right box
    // cannot split. Its lower bound must remain even after splitting
    // the other box at 9.9.
    let r = minimize(
        &[span(D::new(98, 1), 11)?],
        2,
        &D::ZERO,
        8,
        |[x], _| {
            if x.contains(D::from(11)) {
                span(0, 1)
            } else {
                span(D::new(2, 1), 1)
            }
        },
        |_, _| point(D::new(5, 1)),
    )?;
    assert_eq!((r.stop, r.splits, r.pruned), (Stop::Stalled, 2, 0));
    assert_eq!(r.minimum, span(0, D::new(5, 1))?);
    assert_eq!(r.point_evaluations, 4); // the other midpoints round to previous probes
    // A rounded midpoint outside the interval is clipped for probing.
    let narrow = span(D::new(11, 1), D::new(12, 1))?;
    let r = minimize(
        core::array::from_ref(&narrow),
        1,
        &D::ZERO,
        3,
        |_, _| span(0, 1),
        |[x], _| {
            assert!(narrow.contains(x.clone()));
            point(1)
        },
    )?;
    assert_eq!((r.stop, r.point_evaluations), (Stop::Stalled, 2));
    Ok(())
}

#[test]
fn upward_gap_and_strict_pruning() -> Test {
    for (target, stop) in [
        (D::new(1401, 3), Stop::Budget),
        (D::new(15, 1), Stop::Target),
    ] {
        let r = minimize(
            &[span(0, 1)?],
            2,
            &target,
            0,
            |_, _| span(-1, 1),
            |_, _| point(D::new(401, 3)),
        )?;
        assert_eq!(r.gap, D::new(15, 1));
        assert_eq!(r.stop, stop);
    }
    // Children with lower bound equal to the incumbent can contain
    // global minimizers. Neither should be counted as strictly pruned.
    let r = minimize(
        &[span(0, 1)?],
        16,
        &D::ZERO,
        1,
        |[x], _| {
            if x.contains(D::ZERO) && x.contains(D::ONE) {
                span(-1, 1)
            } else {
                span(0, 1)
            }
        },
        |_, _| point(0),
    )?;
    assert_eq!((r.stop, r.pruned), (Stop::Target, 0));
    Ok(())
}

#[test]
fn inconsistent_point_ranges_and_pruned_boundaries_fail() -> Test {
    let run = |images: &[Bounds]| {
        let mut next = images.iter();
        minimize(
            &[span(0, 1)?],
            16,
            &D::ZERO,
            3,
            |_, _| next.next().cloned().ok_or(RealError::Unresolved),
            |[x], _| point(x + D::new(1, 1)),
        )
    };
    assert_eq!(run(&[span(-1, 1)?]), Err(RealError::Domain));
    let root = span(-1, 2)?;
    assert_eq!(run(&[root.clone(), span(3, 5)?]), Err(RealError::Domain));
    // A later child conflicts with the pruned right neighbor at x=0.5.
    let pruned = span(D::new(6, 1), 2)?;
    assert_eq!(
        run(&[
            root.clone(),
            root.clone(),
            pruned.clone(),
            root.clone(),
            span(-1, D::new(5, 1))?
        ]),
        Err(RealError::Domain)
    );
    assert_eq!(
        run(&[root.clone(), root, pruned]),
        Err(RealError::Unresolved)
    );
    let err = minimize(
        &[span(0, 1)?],
        16,
        &D::ZERO,
        1,
        |_, _| span(0, 1),
        |_, _| Err(RealError::Arithmetic(ConversionError::Inexact)),
    );
    assert_eq!(err, Err(RealError::Arithmetic(ConversionError::Inexact)));
    Ok(())
}

#[test]
fn limits_are_checked_before_search() -> Test {
    let run = |p, target: D, max| {
        minimize(
            &[point(1)?],
            p,
            &target,
            max,
            |_, _| Err(RealError::Unresolved),
            |_, _| point(0),
        )
    };
    for (p, max) in [
        (0, 0),
        (Context::MAX_PRECISION + 1, 0),
        (1, numkit::real::global::MAX_SPLITS + 1),
    ] {
        assert_eq!(run(p, D::ZERO, max), Err(RealError::Limit));
    }
    for value in [-D::ONE, D::INFINITY, D::NAN] {
        assert_eq!(run(1, value, 0), Err(RealError::Domain));
    }
    let giant = point("1".repeat(4097).parse::<D>()?)?;
    let r = minimize(
        core::array::from_ref(&giant),
        4097,
        giant.as_bounds().0,
        0,
        |_, _| Ok(giant.clone()),
        |_, _| Ok(giant.clone()),
    )?;
    assert_eq!(r.minimum, giant);
    assert_eq!(
        minimize(
            &[span(0, 1)?],
            16,
            &D::ZERO,
            0,
            |_, _| point(0),
            |_, _| Ok(giant.clone())
        ),
        Err(RealError::Domain)
    );
    assert_eq!(
        minimize(&[], 16, &D::ZERO, 0, |_, _| point(0), |_, _| point(0)),
        Err(RealError::Limit)
    );
    let huge: D = format!("9e{MAX_EXPONENT}").parse()?;
    let r = minimize(
        &[span(0, 1)?],
        8,
        &D::ZERO,
        0,
        |_, _| span(-&huge, huge.clone()),
        |_, _| point(huge.clone()),
    );
    assert_eq!(r, Err(RealError::Arithmetic(ConversionError::Range)));
    Ok(())
}

#[test]
fn full_split_budget_and_nine_plus_axes() -> Test {
    let unit = span(0, 1)?;
    let domain: [Bounds; 8] = core::array::from_fn(|_| unit.clone());
    let r = minimize(
        &domain,
        512,
        &D::ZERO,
        257,
        |_, _| span(0, 2),
        |_, _| point(1),
    )?;
    assert_eq!((r.stop, r.splits, r.pruned), (Stop::Budget, 257, 0));
    assert_eq!((r.box_evaluations, r.point_evaluations), (515, 517));
    assert_eq!(r.minimum, span(0, 1)?);

    // 9 coordinates: sum of (xᵢ − 1/2)² over [0, 1]^9 attains 0 at the initial midpoint.
    let half = point(D::new(5, 1))?;
    let domain9: [Bounds; 9] = core::array::from_fn(|_| unit.clone());
    let sum_sq_box = |xs: &[Bounds], mut cx: Context| -> Result<Bounds, RealError> {
        let mut total = point(0)?;
        for x in xs {
            let term = x.sub_with(&half, &mut cx)?.square_with(&mut cx)?;
            total = total.add_with(&term, &mut cx)?;
        }
        Ok(total)
    };
    let sum_sq_pt = |xs: &[D], mut cx: Context| -> Result<Bounds, RealError> {
        let mut total = point(0)?;
        for x in xs {
            let term = point(x.clone())?
                .sub_with(&half, &mut cx)?
                .square_with(&mut cx)?;
            total = total.add_with(&term, &mut cx)?;
        }
        Ok(total)
    };
    let r9 = minimize(
        &domain9,
        16,
        &D::ZERO,
        4,
        |xs, cx| sum_sq_box(xs, cx),
        |xs, cx| sum_sq_pt(xs, cx),
    )?;
    assert_eq!(r9.stop, Stop::Target);
    assert_eq!(r9.gap, D::ZERO);
    assert_eq!(r9.point, core::array::from_fn(|_| D::new(5, 1)));
    assert_eq!(r9.minimum, point(0)?);

    // 12 coordinates: minimize Σᵢ xᵢ over [0, 2]^12 with nontrivial splits.
    let domain12: [Bounds; 12] = core::array::from_fn(|i| {
        if i == 0 {
            span(0, 2).expect("valid span")
        } else {
            span(1, 3).expect("valid span")
        }
    });
    let r12 = minimize(
        &domain12,
        16,
        &D::ZERO,
        6,
        |xs, mut cx| {
            let mut sum = point(0)?;
            for x in xs {
                sum = sum.add_with(x, &mut cx)?;
            }
            Ok(sum)
        },
        |xs, _| point(xs.iter().cloned().sum::<D>()),
    )?;
    assert_eq!(r12.stop, Stop::Target);
    assert_eq!(r12.gap, D::ZERO);
    assert_eq!(r12.minimum, point(11)?);
    assert_eq!(
        r12.point,
        core::array::from_fn(|i| if i == 0 { D::ZERO } else { D::ONE })
    );

    // 10 coordinates reaching Budget stop while preserving enclosure:
    // minimize Σ (xᵢ − 1)² over [0, 4]^10 (minimum 0 is at interior (1,...,1)).
    let one = point(1)?;
    let domain10: [Bounds; 10] = core::array::from_fn(|_| span(0, 4).expect("valid span"));
    let r10 = minimize(
        &domain10,
        16,
        &D::ZERO,
        3,
        |xs, mut cx| {
            let mut sum = point(0)?;
            for x in xs {
                let d = x.sub_with(&one, &mut cx)?.square_with(&mut cx)?;
                sum = sum.add_with(&d, &mut cx)?;
            }
            Ok(sum)
        },
        |xs, mut cx| {
            let mut sum = point(0)?;
            for x in xs {
                let d = point(x.clone())?
                    .sub_with(&one, &mut cx)?
                    .square_with(&mut cx)?;
                sum = sum.add_with(&d, &mut cx)?;
            }
            Ok(sum)
        },
    )?;
    assert_eq!((r10.stop, r10.splits), (Stop::Budget, 3));
    assert!(r10.minimum.contains(D::ZERO));
    Ok(())
}
