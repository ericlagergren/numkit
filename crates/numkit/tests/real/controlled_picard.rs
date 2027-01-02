//! Accuracy retries, signed time and error accumulation in Picard trajectories.
use numkit::{
    Context, Decimal as D, MAX_EXPONENT,
    real::{
        Bounds, RealError,
        picard::{Adaptive, AdaptiveStop as Stop, Field, integrate, integrate_controlled},
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}
fn limits(max_trials: usize) -> Adaptive {
    Adaptive {
        precision: 16,
        refinements: 0,
        max_trials,
    }
}
fn cubic(t: &Bounds, _: &[Bounds; 1], mut cx: Context) -> Result<Field<1>, RealError> {
    Ok(Field {
        value: [t.square_with(&mut cx)?.mul_with(&point(3)?, &mut cx)?],
        time: [t.mul_with(&point(6)?, &mut cx)?],
        jacobian: [[point(0)?]],
    })
}

#[test]
fn cubic_every_prefix_exact_acceptance_boundary_and_shared_ends() -> Test {
    // y=t³. On a step of length l, A=6t gives d=3l³/2.
    // The exact local remainder at the endpoint is ±l³/2.
    let goal = D::new(234375, 7);
    let cube = |x: &D| x * x * x;
    for (a, b) in [(D::ZERO, D::ONE), (D::ONE, D::ZERO)] {
        let step = (&b - &a) * D::new(25, 2);
        for (budget, accepted) in [0, 0, 0, 1, 2, 2, 3, 4].into_iter().enumerate() {
            let r = integrate_controlled(
                &[point(a.clone())?],
                &a,
                &b,
                limits(budget),
                core::array::from_ref(&goal),
                |_, _, _, _| Ok([span(-4, 4)?]),
                cubic,
            )?;
            let p = &r.progress;
            assert_eq!(p.accepted, accepted);
            assert_eq!(p.rejected, budget - accepted);
            assert_eq!(r.accuracy_rejections, p.rejected);
            assert_eq!(p.evaluations, 2 * budget);
            assert_eq!(
                p.stop,
                if budget == 7 {
                    Stop::Reached
                } else {
                    Stop::Budget
                }
            );
            assert_eq!(p.time, &a + &step * D::from(accepted));
            assert!(p.endpoint[0].contains(cube(&p.time)));
            assert_eq!(r.segments.len(), accepted);
            let mut nominal = a.clone();
            for (i, segment) in r.segments.iter().enumerate() {
                let start = &a + &step * D::from(i);
                let end = &start + &step;
                let middle = (&start + &end) * D::new(5, 1);
                assert_eq!(segment.from, start);
                assert_eq!(segment.to, end);
                assert_eq!(segment.velocity[0], D::from(3) * &start * &start);
                assert_eq!(segment.acceleration[0], D::from(6) * &middle);
                assert_eq!(segment.local_error[0], goal);
                assert_eq!(segment.error[0], &goal * D::from(i + 1));
                assert_eq!(segment.constant[0], point(nominal.clone())?);
                nominal = cube(&end) + cube(&step) * D::new(5, 1) * D::from(i + 1);
                let whole =
                    segment.enclose(&point(start.clone())?.hull(point(end.clone())?), 16)?;
                for t in [start, middle, end] {
                    let x = cube(&t);
                    assert!(segment.enclose(&point(t)?, 16)?[0].contains(x.clone()));
                    assert!(whole[0].contains(x));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn local_goal_applies_to_each_row_of_a_coupled_system() -> Test {
    // x=3t², y=t³/2. A₁=6 from f_t, A₂=3t from Jf.
    let r = integrate_controlled(
        &[point(0)?, point(0)?],
        &D::ZERO,
        &D::ONE,
        limits(3),
        &[D::ZERO, D::new(9375, 5)],
        |_, _, _, _| Ok([span(0, 8)?, span(0, 8)?]),
        |t, [x, _], mut cx| {
            Ok(Field {
                value: [
                    t.mul_with(&point(6)?, &mut cx)?,
                    x.div_with(&point(2)?, &mut cx)?,
                ],
                time: [point(6)?, point(0)?],
                jacobian: [[point(0)?, point(0)?], [point(D::new(5, 1))?, point(0)?]],
            })
        },
    )?;
    assert_eq!(
        (r.progress.stop, r.progress.accepted, r.accuracy_rejections),
        (Stop::Reached, 2, 1)
    );
    for s in &r.segments {
        assert_eq!(s.local_error, [D::ZERO, D::new(9375, 5)]);
        assert_eq!(s.error[0], D::ZERO);
        let mid = (&s.from + &s.to) * D::new(5, 1);
        let [x, y] = s.enclose(&point(mid.clone())?, 16)?;
        assert_eq!(x, point(D::from(3) * &mid * &mid)?);
        assert!(y.contains(&mid * &mid * &mid * D::new(5, 1)));
    }
    Ok(())
}

#[test]
fn nonlinear_acceleration_and_initial_uncertainty() -> Test {
    // y′=y², y(0) in [4/5,1]. Two extreme trajectories have
    // exact values 4/(5−4t) and 1/(1−t).
    let mut work = limits(100);
    work.refinements = 4;
    let r = integrate_controlled(
        &[span(D::new(8, 1), 1)?],
        &D::ZERO,
        &D::new(25, 2),
        work,
        &[D::new(5, 3)],
        |_, _, _, _| Ok([span(0, 2)?]),
        |_, [x], mut cx| {
            Ok(Field {
                value: [x.square_with(&mut cx)?],
                time: [point(0)?],
                jacobian: [[x.add_with(x, &mut cx)?]],
            })
        },
    )?;
    assert_eq!(r.progress.stop, Stop::Reached);
    assert!(r.progress.rejected > r.accuracy_rejections && r.accuracy_rejections > 0);
    for s in &r.segments {
        assert!(s.local_error[0] <= D::new(5, 3));
        assert!(s.error[0] > D::new(1, 1));
        for fraction in [0, 25, 50, 75, 100] {
            let t = &s.from + (&s.to - &s.from) * D::new(fraction, 2);
            let [enclosure] = s.enclose(&point(t.clone())?, 32)?;
            let (lo, hi) = enclosure.as_bounds();
            assert!(lo * (D::from(5) - D::from(4) * &t) <= D::from(4));
            assert!(hi * (D::ONE - &t) >= D::ONE);
        }
    }
    Ok(())
}

#[test]
fn uncertainty_can_dominate_a_zero_truncation_goal() -> Test {
    // Every fixed slope c in [1,3] is possible. A=0 throughout.
    let initial = [span(-1, 1)?];
    let tube = |_: &D, _: &D, _: &[Bounds; 1], _: Context| Ok([span(-2, 6)?]);
    let field = |_: &Bounds, _: &[Bounds; 1], _: Context| {
        Ok(Field {
            value: [span(1, 3)?],
            time: [point(0)?],
            jacobian: [[point(0)?]],
        })
    };
    let direct = integrate(&initial, &D::ZERO, &D::ONE, limits(1), tube, field)?;
    let r = integrate_controlled(
        &initial,
        &D::ZERO,
        &D::ONE,
        limits(1),
        &[D::ZERO],
        tube,
        field,
    )?;
    assert_eq!(r.progress, direct);
    let s = &r.segments[0];
    assert_eq!(s.local_error[0], D::ZERO);
    assert_eq!(s.velocity[0], D::from(2));
    assert_eq!(s.error[0], D::from(2));
    assert_eq!(s.enclose(&point(1)?, 16)?, [span(0, 4)?]);
    assert_eq!(s.enclose(&span(-1, 0)?, 16), Err(RealError::Domain));
    assert_eq!(s.enclose(&point(0)?, usize::MAX), Err(RealError::Limit));
    Ok(())
}

#[test]
fn outward_nominal_rounding_survives_a_shared_endpoint() -> Test {
    // Both the position and constant slope are exact but longer than
    // p+16 digits. The true trajectory equals the nominal polynomial.
    let v = D::new(12345678901234567890123456789, 29);
    let mut work = limits(3);
    work.precision = 1;
    let r = integrate_controlled(
        &[point(v.clone())?],
        &D::ZERO,
        &D::ONE,
        work,
        &[D::ZERO],
        |a, b, _, _| {
            if a == &D::ZERO && b == &D::ONE {
                Err(RealError::Unresolved)
            } else {
                Ok([span(0, 1)?])
            }
        },
        |_, _, _| {
            Ok(Field {
                value: [point(v.clone())?],
                time: [point(0)?],
                jacobian: [[point(0)?]],
            })
        },
    )?;
    assert_eq!(r.progress.stop, Stop::Reached);
    assert_eq!(r.accuracy_rejections, 0);
    let mid = &v * D::new(15, 1);
    assert!(!r.segments[1].constant[0].is_singleton());
    assert!(r.segments[1].constant[0].contains(mid.clone()));
    for s in &r.segments {
        assert_eq!(s.error[0], D::ZERO);
        let [x] = s.enclose(&point(D::new(5, 1))?, 64)?;
        assert!(x.contains(mid.clone()));
    }
    let [x] = r.segments[1].enclose(&point(1)?, 64)?;
    assert!(x.contains(&v + &v));
    Ok(())
}

#[test]
fn uneven_cuts_and_accuracy_stall_keep_a_certified_prefix() -> Test {
    // Midpoints at 17 digits cut off 100 then stagnate on the last
    // 50 units. Use a loose derivative enclosure for a constant field.
    let a = D::from(1_000_000_000_000_000_000i128);
    let b = &a + D::from(150);
    let cut = &a + D::from(100);
    let mut work = limits(4);
    work.precision = 1;
    let r = integrate_controlled(
        &[point(0)?],
        &a,
        &b,
        work,
        &[D::from(5000)],
        |_, _, _, _| Ok([span(0, 200)?]),
        |t, _, _| {
            let radius = if t.as_bounds().0 == &cut { 10 } else { 1 };
            Ok(Field {
                value: [point(1)?],
                time: [span(-radius, radius)?],
                jacobian: [[point(0)?]],
            })
        },
    )?;
    assert_eq!(r.progress.stop, Stop::Stalled);
    assert_eq!(r.accuracy_rejections, 2);
    assert_eq!(r.progress.time, cut);
    assert_eq!(r.progress.endpoint, [point(100)?]);
    assert_eq!(r.segments.len(), 1);
    assert_eq!(r.segments[0].local_error[0], D::from(5000));
    Ok(())
}

#[test]
fn never_square_the_duration_in_isolation() -> Test {
    let e = MAX_EXPONENT / 2 + 1;
    let h = format!("1e{e}").parse::<D>()?;
    let slope = format!("1e-{e}").parse::<D>()?;
    let r = integrate_controlled(
        &[point(0)?],
        &D::ZERO,
        &h,
        limits(1),
        &[D::ZERO],
        |_, _, _, _| Ok([span(0, 1)?]),
        |_, _, _| {
            Ok(Field {
                value: [point(slope.clone())?],
                time: [point(0)?],
                jacobian: [[point(0)?]],
            })
        },
    )?;
    assert_eq!(r.progress.stop, Stop::Reached);
    let s = &r.segments[0];
    assert_eq!(s.error, [D::ZERO]);
    assert_eq!(s.enclose(&point(h)?, 16)?, [point(1)?]);
    Ok(())
}

#[test]
fn empty_prefix_and_invalid_goals_require_no_callbacks() -> Test {
    let run = |goal, b| {
        integrate_controlled(
            &[point(0)?],
            &D::ZERO,
            &b,
            limits(0),
            &[goal],
            |_, _, _, _| panic!(),
            |_, _, _| panic!(),
        )
    };
    for (b, stop) in [(D::ZERO, Stop::Reached), (D::ONE, Stop::Budget)] {
        let r = run(D::ZERO, b.clone())?;
        assert_eq!(r.progress.stop, stop);
        assert!(r.segments.is_empty());
        for g in [-D::ONE, D::NAN] {
            assert_eq!(run(g, b.clone()), Err(RealError::Domain));
        }
        assert_eq!(run("1".repeat(4097).parse()?, b)?.progress.stop, stop);
    }
    Ok(())
}

#[test]
fn nine_coordinate_controlled_segments_and_enclosure() -> Test {
    // y'ᵢ = 3t² for i = 8 and y'ᵢ = 1 for i < 8, starting at 0 on [0, 1].
    let zero = point(0)?;
    let one = point(1)?;
    let initial: [Bounds; 9] = core::array::from_fn(|_| zero.clone());
    let mut goals = [const { D::ZERO }; 9];
    goals[8] = D::new(234375, 7);
    let r = integrate_controlled(
        &initial,
        &D::ZERO,
        &D::ONE,
        limits(7),
        &goals,
        |_, _, _, _| Ok(core::array::from_fn(|_| span(-4, 4).expect("valid span"))),
        |t, _, mut cx| {
            let mut value = core::array::from_fn(|_| one.clone());
            value[8] = t.square_with(&mut cx)?.mul_with(&point(3)?, &mut cx)?;
            let mut time = core::array::from_fn(|_| zero.clone());
            time[8] = t.mul_with(&point(6)?, &mut cx)?;
            let jacobian = core::array::from_fn(|_| core::array::from_fn(|_| zero.clone()));
            Ok(Field {
                value,
                time,
                jacobian,
            })
        },
    )?;
    assert_eq!(r.progress.stop, Stop::Reached);
    assert_eq!(r.progress.accepted, 4);
    assert_eq!(r.accuracy_rejections, 3);
    let last = r.segments.last().ok_or("missing segment")?;
    let at_end = last.enclose(&point(1)?, 16)?;
    for (i, x) in at_end.iter().enumerate() {
        assert!(x.contains(D::ONE), "coord {i} missed 1");
    }
    Ok(())
}
