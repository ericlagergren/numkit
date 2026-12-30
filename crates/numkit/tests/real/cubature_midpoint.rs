//! Signed tensor midpoint estimates and consistency checks.
use numkit::{
    Context, Decimal as D, MAX_EXPONENT,
    real::{
        Bounds, RealError,
        cubature::{Midpoint, Stop, integrate, integrate_midpoint},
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
fn mixed_quadratic_uses_signed_pure_partials() -> Test {
    // x² − 4y² + xy has averages 1, −28, 5/4 on this rectangle.
    let value = |[x, y]: &[Bounds; 2], cx: &mut Context| -> Result<Bounds, RealError> {
        let xx = x.square_with(cx)?;
        let yy = y.square_with(cx)?;
        let difference = point(-4)?.mul_add_with(&yy, &xx, cx)?;
        Ok(x.mul_add_with(y, &difference, cx)?)
    };
    for sign in [1, -1] {
        let (a, b) = if sign == 1 { (-1, 2) } else { (2, -1) };
        let r = integrate_midpoint(
            &[D::from(a), D::ONE],
            &[D::from(b), D::from(4)],
            16,
            &D::ZERO,
            1,
            |x, m, mut cx| {
                Ok(Midpoint {
                    range: value(x, &mut cx)?,
                    center: value(m, &mut cx)?,
                    second: [point(2)?, point(-8)?],
                })
            },
        )?;
        assert_eq!((r.stop, r.evaluations), (Stop::Target, 1));
        assert_eq!(
            r.bounds,
            Bounds::singleton(D::new(-23175 * i128::from(sign), 2))?
        );
    }
    Ok(())
}

#[test]
fn one_joint_call_for_eight_axis_multiaffine_product() -> Test {
    let value = |x: &[Bounds; 8], cx: &mut Context| -> Result<Bounds, RealError> {
        let mut product = point(1)?;
        for t in x {
            product = product.mul_with(t, cx)?;
        }
        Ok(product)
    };
    let from = [const { D::ZERO }; 8];
    let to = core::array::from_fn(|_| D::from(2));
    let zero = point(0)?;
    let r = integrate_midpoint(&from, &to, 8, &D::ZERO, 1, |x, m, mut cx| {
        Ok(Midpoint {
            range: value(x, &mut cx)?,
            center: value(m, &mut cx)?,
            second: core::array::from_fn(|_| zero.clone()),
        })
    })?;
    assert_eq!(
        (r.stop, r.evaluations, r.bounds),
        (Stop::Target, 1, point(256)?)
    );
    Ok(())
}

#[test]
fn adjacent_averages_may_be_disjoint() -> Test {
    // x⁴ on [0,2] has parent mean in [1,9]. Its children have means
    // bounded by [1/16,9/16] and [89/16,113/16] respectively.
    let run = |panels| {
        integrate_midpoint(
            &[D::ZERO],
            &[D::from(2)],
            24,
            &D::from(2),
            panels,
            |[x], [m], mut cx| {
                let xx = x.square_with(&mut cx)?;
                let mm = m.square_with(&mut cx)?;
                Ok(Midpoint {
                    range: xx.square_with(&mut cx)?,
                    center: mm.square_with(&mut cx)?,
                    second: [xx.mul_with(&point(12)?, &mut cx)?],
                })
            },
        )
    };
    let parent = run(1)?;
    assert_eq!((parent.stop, parent.bounds), (Stop::Budget, span(2, 18)?));
    let r = run(2)?;
    assert_eq!((r.stop, r.panels, r.evaluations), (Stop::Target, 2, 3));
    assert_eq!(r.bounds, Bounds::new(D::new(5625, 3), D::new(7625, 3))?);
    assert!(r.bounds.contains(D::new(64, 1)));
    Ok(())
}

#[test]
fn exponential_refines_faster_than_whole_box_range_on_this_grid() -> Test {
    let from = [D::ZERO, D::ZERO];
    let to = [D::ONE, D::ONE];
    let value = |[x, y]: &[Bounds; 2], cx: &mut Context| -> Result<Bounds, RealError> {
        Ok(x.add_with(y, cx)?.exp_with(cx)?)
    };
    let baseline = integrate(&from, &to, 16, &D::ZERO, 8, |x, mut cx| value(x, &mut cx))?;
    let r = integrate_midpoint(&from, &to, 16, &D::ZERO, 8, |x, m, mut cx| {
        let range = value(x, &mut cx)?;
        Ok(Midpoint {
            range: range.clone(),
            center: value(m, &mut cx)?,
            second: [range.clone(), range],
        })
    })?;
    assert_eq!((baseline.evaluations, r.evaluations), (15, 15));
    // The analytic integral is (e-1)². Independent adjacent bounds on
    // e from Arb at 96 decimal digits.
    let mut cx = Context::new(80)?;
    let e: D = "2.718281828459045235360287471352662497757247093699959574966967".parse()?;
    let z = e - D::ONE;
    let exact = Bounds::new(z.clone(), z + D::new(1, 60))?.square_with(&mut cx)?;
    assert!(r.bounds.encloses(exact.clone()));
    assert!(baseline.bounds.encloses(exact));
    assert!(r.bounds.width_with(&mut cx)? * D::from(10) < baseline.bounds.width_with(&mut cx)?);
    Ok(())
}

#[test]
fn center_encloses_geometric_midpoint_at_low_precision() -> Test {
    let tiny = D::new(1, 30);
    let end = D::ONE + &tiny;
    let center = D::ONE + D::new(5, 31);
    let r = integrate_midpoint(&[D::ONE], &[end], 1, &D::ZERO, 4, |[x], [m], cx| {
        assert_eq!(cx.precision(), 1);
        assert!(m.contains(center.clone()) && !m.is_singleton());
        assert!(x.encloses(m.clone()));
        Ok(Midpoint {
            range: x.clone(),
            center: m.clone(),
            second: [point(0)?],
        })
    })?;
    assert!(r.bounds.contains(tiny * center));
    assert_eq!(r.stop, Stop::Stalled);
    Ok(())
}

#[test]
fn avoid_overflow_in_center_and_zero_curvature() -> Test {
    let number = |n: &str| format!("{n}e{MAX_EXPONENT}").parse::<D>();
    let center = number("8.5")?;
    let r = integrate_midpoint(
        &[number("8")?],
        &[number("9")?],
        8,
        &D::ZERO,
        1,
        |_, [m], _| {
            assert!(m.contains(center.clone()));
            Ok(Midpoint {
                range: point(1)?,
                center: point(1)?,
                second: [point(0)?],
            })
        },
    )?;
    assert_eq!(r.stop, Stop::Target);
    assert_eq!(r.bounds, Bounds::singleton(number("1")?)?);
    Ok(())
}

#[test]
fn derivative_ranges_intersect_across_levels_and_neighbors() -> Test {
    let run = |bounds: &[Bounds]| {
        let mut derivatives = bounds.iter();
        integrate_midpoint(&[D::ZERO], &[D::ONE], 24, &D::ZERO, 2, |_, _, _| {
            Ok(Midpoint {
                range: span(-5, 5)?,
                center: span(-1, 1)?,
                second: [derivatives.next().cloned().ok_or(RealError::Unresolved)?],
            })
        })
    };
    assert_eq!(run(&[point(0)?, point(1)?]), Err(RealError::Domain));
    assert_eq!(
        run(&[span(0, 1)?, point(0)?, point(1)?]),
        Err(RealError::Domain)
    );
    assert_eq!(run(&[point(0)?, point(0)?]), Err(RealError::Unresolved));
    let r = run(&[point(0)?, span(-1, 1)?, span(-1, 1)?])?;
    assert_eq!(r.bounds, span(-1, 1)?);
    Ok(())
}

#[test]
fn contradictory_mean_or_center_and_invalid_limits() -> Test {
    let run = |value: Bounds, second: Bounds| {
        integrate_midpoint(&[D::ZERO], &[D::ONE], 24, &D::ZERO, 1, |_, _, _| {
            Ok(Midpoint {
                range: span(0, 1)?,
                center: value.clone(),
                second: [second.clone()],
            })
        })
    };
    assert_eq!(run(point(2)?, point(0)?), Err(RealError::Domain));
    assert_eq!(run(point(1)?, point(24)?), Err(RealError::Domain));
    let giant = Bounds::singleton("9".repeat(4097).parse()?)?;
    assert_eq!(run(giant.clone(), point(0)?), Err(RealError::Domain));
    assert_eq!(run(point(1)?, giant), Err(RealError::Domain));
    let f = |a, b| {
        integrate_midpoint(&[D::ZERO], &[a], 16, &D::ZERO, b, |_, _, _| {
            Err(RealError::Unresolved)
        })
    };
    assert_eq!(f(D::ONE, 0), Err(RealError::Limit));
    assert_eq!(f(D::ONE, 1), Err(RealError::Unresolved));
    assert_eq!(f(D::ZERO, 1)?.evaluations, 0);
    Ok(())
}

#[test]
fn nine_and_ten_axis_midpoint_rules() -> Test {
    // 9-axis multiaffine product on [0, 2]^9: exact integral is 512.
    let from9 = [const { D::ZERO }; 9];
    let to9 = core::array::from_fn(|_| D::from(2));
    let zero = point(0)?;
    let product = |x: &[Bounds; 9], cx: &mut Context| -> Result<Bounds, RealError> {
        let mut p = point(1)?;
        for t in x {
            p = p.mul_with(t, cx)?;
        }
        Ok(p)
    };
    let r9 = integrate_midpoint(&from9, &to9, 16, &D::ZERO, 1, |x, m, mut cx| {
        Ok(Midpoint {
            range: product(x, &mut cx)?,
            center: product(m, &mut cx)?,
            second: core::array::from_fn(|_| zero.clone()),
        })
    })?;
    assert_eq!(
        (r9.stop, r9.evaluations, r9.bounds),
        (Stop::Target, 1, point(512)?)
    );

    // 10-axis separable quadratic Σ xᵢ² on [0, 1]^10: exact integral is 10/3.
    let from10 = [const { D::ZERO }; 10];
    let to10 = [const { D::ONE }; 10];
    let two = point(2)?;
    let sum_sq = |x: &[Bounds; 10], cx: &mut Context| -> Result<Bounds, RealError> {
        let mut s = point(0)?;
        for t in x {
            s = s.add_with(&t.square_with(cx)?, cx)?;
        }
        Ok(s)
    };
    let r10 = integrate_midpoint(&from10, &to10, 16, &D::ZERO, 4, |x, m, mut cx| {
        Ok(Midpoint {
            range: sum_sq(x, &mut cx)?,
            center: sum_sq(m, &mut cx)?,
            second: core::array::from_fn(|_| two.clone()),
        })
    })?;
    assert_eq!(r10.stop, Stop::Budget);
    assert!(
        r10.bounds
            .mul_with(&point(3)?, &mut Context::new(24)?)?
            .contains(D::from(10))
    );
    Ok(())
}
