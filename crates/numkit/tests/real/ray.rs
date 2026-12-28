//! Signed finite panels, infinite tails and complete partition checks.
use numkit::{
    Context, Decimal as D, Rational as Q,
    real::{
        Bounds, ImproperIntegral, ImproperStop, RaySide, RayTail, RealError, RealSet, SetImage,
        integrate_ray,
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn unit() -> Test<Bounds> {
    Ok(Bounds::new(D::ZERO, D::ONE)?)
}

fn exponential(envelope: Bounds) -> RayTail {
    RayTail::Exponential {
        envelope,
        rate: D::ONE,
    }
}

fn zero() -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(D::ZERO)?)
}

fn check(r: &ImproperIntegral, tolerance: &D, budget: usize, p: usize) -> Test {
    let mut cx = Context::new(p)?;
    let total = r.finite.add_with(&r.tail, &mut cx)?;
    assert!(total.encloses(r.bounds.clone()));
    assert_eq!(
        r.stop == ImproperStop::Target,
        r.bounds.width_with(&mut cx)? <= *tolerance
    );
    assert!(r.splits + r.extensions <= budget);
    if r.stop == ImproperStop::Budget {
        assert_eq!(r.splits + r.extensions, budget);
    }
    Ok(())
}

#[test]
fn signed_exponential_and_work_accounting() -> Test {
    // Integrate exp(−|x|) on the right, and its negative on the left.
    // Bound each finite integral by length times the range.
    let tolerance = D::new(6, 2);
    for side in [RaySide::Left, RaySide::Right] {
        let left = side == RaySide::Left;
        let initial = if left { unit()?.try_neg()? } else { unit()? };
        let mut previous: Option<Bounds> = None;
        for budget in [0, 1, 4, 16, 128] {
            let (mut panels, mut tails) = (0, 0);
            let r = integrate_ray(
                &initial,
                side,
                12,
                &tolerance,
                budget,
                |x, mut cx| {
                    assert!(x.as_bounds().0 < x.as_bounds().1);
                    panels += 1;
                    let length = Bounds::singleton(x.as_bounds().1.clone())?
                        .sub_with(&Bounds::singleton(x.as_bounds().0.clone())?, &mut cx)?;
                    let f = if left {
                        x.exp_with(&mut cx)?.try_neg()?
                    } else {
                        x.clone().try_neg()?.exp_with(&mut cx)?
                    };
                    Ok(length.mul_with(&f, &mut cx)?)
                },
                |c, mut cx| {
                    tails += 1;
                    let upper = Bounds::singleton(-c.abs())?
                        .exp_with(&mut cx)?
                        .into_bounds()
                        .1;
                    let envelope = Bounds::new(D::ZERO, upper)?;
                    Ok(exponential(if left {
                        envelope.try_neg()?
                    } else {
                        envelope
                    }))
                },
            )?;
            check(&r, &tolerance, budget, 12)?;
            assert!(r.bounds.contains(if left { -D::ONE } else { D::ONE }));
            assert_eq!(panels, 1 + 2 * r.splits + r.extensions);
            assert_eq!(tails, 1 + r.extensions);
            if let Some(x) = previous {
                assert!(x.encloses(r.bounds.clone()));
            }
            previous = Some(r.bounds);
            if budget == 128 {
                assert_eq!(r.stop, ImproperStop::Target);
                assert!(r.extensions > 0 && r.splits > 0);
            } else if budget <= 4 {
                assert_eq!(r.stop, ImproperStop::Budget);
            }
        }
    }
    Ok(())
}

fn atan(x: &D, p: usize) -> Result<Bounds, RealError> {
    match RealSet::from(Bounds::singleton(x.clone())?).atan_at(p)? {
        SetImage::Defined(x) => Ok(x),
        _ => Err(RealError::Unresolved),
    }
}

#[test]
fn cauchy_integral_on_both_half_lines() -> Test {
    // For x ≥ c > 0, 1/(1+x²) ≤ (1/c²) (1+(x−c)/c)⁻².
    let reference = Bounds::new(
        "1.57079632679489661923132169".parse()?,
        "1.57079632679489661923132170".parse()?,
    )?;
    let goal = D::new(1, 8);
    for side in [RaySide::Left, RaySide::Right] {
        let initial = if side == RaySide::Left {
            unit()?.try_neg()?
        } else {
            unit()?
        };
        let r = integrate_ray(
            &initial,
            side,
            16,
            &goal,
            32,
            |x, mut cx| {
                let (a, b) = x.as_bounds();
                Ok(atan(b, 18)?.sub_with(&atan(a, 18)?, &mut cx)?)
            },
            |c, mut cx| {
                let c2 = Bounds::singleton(c.clone())?.square_with(&mut cx)?;
                let hi = Bounds::singleton(D::ONE)?
                    .div_with(&c2, &mut cx)?
                    .into_bounds()
                    .1;
                Ok(RayTail::Power {
                    envelope: Bounds::new(D::ZERO, hi)?,
                    scale: c.abs(),
                    exponent: 2,
                })
            },
        )?;
        check(&r, &goal, 32, 16)?;
        assert_eq!(r.stop, ImproperStop::Target);
        assert!(r.bounds.encloses(reference.clone()));
        assert_eq!(r.extensions, 27);
        assert_eq!(r.splits, 0);
        assert_eq!(r.cutoff.abs(), D::from(1 << 27));
    }
    Ok(())
}

#[test]
fn exact_cancellation_and_power_weights() -> Test {
    // Finite part −1 followed by exp(1−x) on [1,+∞).
    let r = integrate_ray(
        &unit()?,
        RaySide::Right,
        12,
        &D::ZERO,
        0,
        |_, _| Ok(Bounds::singleton(-D::ONE)?),
        |_, _| Ok(exponential(Bounds::singleton(D::ONE)?)),
    )?;
    assert_eq!(r.stop, ImproperStop::Target);
    assert_eq!(r.bounds, zero()?);

    let e = Bounds::new(D::from(-3), D::from(7))?;
    for exponent in [2, 4, 19, u32::MAX] {
        for digits in [1, 7, 32] {
            let tail = RayTail::Power {
                envelope: e.clone(),
                scale: D::from(11),
                exponent,
            };
            let r = tail.integral_at(digits)?;
            let (l, h) = r.as_bounds();
            let den = Q::from_integer(i128::from(exponent - 1));
            assert!(l.to_rational()? * &den <= Q::from_integer(-33));
            assert!(h.to_rational()? * &den >= Q::from_integer(77));
        }
    }
    let exp = RayTail::Exponential {
        envelope: e,
        rate: D::from(3),
    }
    .integral_at(2)?;
    let (l, h) = exp.as_bounds();
    assert_eq!(*l, -D::ONE);
    assert_eq!(*h, D::new(24, 1));
    Ok(())
}

#[test]
fn preserve_the_last_complete_partition() -> Test {
    let x = unit()?;
    for fail_tail in [false, true] {
        let expected = integrate_ray(
            &x,
            RaySide::Right,
            8,
            &D::ZERO,
            0,
            |_, _| zero(),
            |_, _| Ok(exponential(x.clone())),
        )?;
        let r = integrate_ray(
            &x,
            RaySide::Right,
            8,
            &D::ZERO,
            8,
            |panel, _| {
                if !fail_tail && panel != &x {
                    return Err(RealError::Unresolved);
                }
                zero()
            },
            |c, _| {
                if c > &D::ONE {
                    return Err(RealError::Unresolved);
                }
                Ok(exponential(x.clone()))
            },
        )?;
        assert_eq!(r.stop, ImproperStop::Unresolved);
        assert_eq!(
            r,
            ImproperIntegral {
                stop: ImproperStop::Unresolved,
                ..expected
            }
        );
    }
    let split = integrate_ray(
        &x,
        RaySide::Right,
        8,
        &D::ZERO,
        3,
        |panel, _| {
            if panel.as_bounds().0 > &D::ZERO {
                return Err(RealError::Unresolved);
            }
            Ok(x.clone())
        },
        |_, _| Ok(exponential(zero()?)),
    )?;
    assert_eq!(split.stop, ImproperStop::Unresolved);
    assert_eq!(split.bounds, x);
    assert_eq!(split.splits, 0);
    assert_eq!(
        integrate_ray(
            &x,
            RaySide::Right,
            8,
            &D::ZERO,
            2,
            |_, _| zero(),
            |_, _| Err(RealError::Unresolved)
        ),
        Err(RealError::Unresolved)
    );
    Ok(())
}

#[test]
fn disjoint_contributions_are_rejected_locally() -> Test {
    // The total intervals overlap, so these contradictions need a
    // local comparison of split vs whole and slab + tail vs old tail.
    let x = unit()?;
    let small = Bounds::new(D::ZERO, D::new(5, 1))?;
    let bad = Bounds::singleton(D::new(6, 1))?;
    let split = integrate_ray(
        &x,
        RaySide::Right,
        8,
        &D::ZERO,
        1,
        |p, _| Ok(if p == &x { x.clone() } else { bad.clone() }),
        |_, _| Ok(exponential(small.clone())),
    );
    assert_eq!(split, Err(RealError::Domain));
    let extension = integrate_ray(
        &x,
        RaySide::Right,
        8,
        &D::ZERO,
        1,
        |p, _| Ok(if p == &x { small.clone() } else { bad.clone() }),
        |c, _| {
            Ok(exponential(if *c == D::ONE {
                x.clone()
            } else {
                bad.clone()
            }))
        },
    );
    assert_eq!(extension, Err(RealError::Domain));
    Ok(())
}

#[test]
fn combined_target_and_stalled_geometry() -> Test {
    let area = Bounds::new(D::ZERO, D::new(6, 1))?;
    let r = integrate_ray(
        &unit()?,
        RaySide::Right,
        10,
        &D::ONE,
        0,
        |_, _| Ok(area.clone()),
        |_, _| Ok(exponential(area.clone())),
    )?;
    // Both widths are below one but their sum exceeds the target.
    assert_eq!(r.stop, ImproperStop::Budget);
    check(&r, &D::ONE, 0, 10)?;

    let tight = Bounds::new(D::ONE, D::new(10001, 4))?;
    let small = integrate_ray(
        &tight,
        RaySide::Right,
        1,
        &D::ZERO,
        255,
        |_, _| Ok(area.clone()),
        |_, _| Ok(exponential(zero()?)),
    )?;
    assert_eq!(small.stop, ImproperStop::Stalled);
    assert_eq!(small.splits + small.extensions, 0);
    for side in [RaySide::Left, RaySide::Right] {
        let domain = Bounds::new(D::ZERO, D::new(9, -16384))?;
        let x = if side == RaySide::Left {
            domain.try_neg()?
        } else {
            domain
        };
        let huge = integrate_ray(
            &x,
            side,
            4096,
            &D::ZERO,
            1,
            |_, _| zero(),
            |_, _| Ok(exponential(area.clone())),
        )?;
        assert_eq!(huge.stop, ImproperStop::Stalled);
        assert_eq!(huge.cutoff.abs(), D::new(9, -16384));
    }
    Ok(())
}

#[test]
fn invalid_requests_and_majorants() -> Test {
    let x = unit()?;
    let invalid = |domain: &Bounds, digits, t: D, budget| {
        integrate_ray(
            domain,
            RaySide::Right,
            digits,
            &t,
            budget,
            |_, _| panic!("bad input reached panel"),
            |_, _| panic!("bad input reached tail"),
        )
    };
    for t in [-D::ONE, D::INFINITY, D::NAN] {
        assert_eq!(invalid(&x, 18, t, 1), Err(RealError::Domain));
    }
    assert_eq!(invalid(&zero()?, 18, D::ZERO, 1), Err(RealError::Domain));
    for (p, s) in [(0, 0), (4097, 1), (1, 256), (usize::MAX, usize::MAX)] {
        assert_eq!(invalid(&x, p, D::ZERO, s), Err(RealError::Limit));
    }
    for value in [
        D::new(1, 16385),
        D::new(1, -16385),
        "1".repeat(4097).parse()?,
    ] {
        let domain = Bounds::new(D::ZERO, value.clone())?;
        assert_eq!(invalid(&domain, 8, D::ZERO, 1), Err(RealError::Limit));
        assert_eq!(invalid(&x, 8, value.clone(), 1), Err(RealError::Limit));
        assert_eq!(
            integrate_ray(
                &x,
                RaySide::Right,
                8,
                &D::ZERO,
                1,
                |_, _| Ok(domain.clone()),
                |_, _| Ok(exponential(zero()?))
            ),
            Err(RealError::Limit)
        );
        assert_eq!(exponential(domain).integral_at(8), Err(RealError::Limit));
        assert_eq!(
            RayTail::Power {
                envelope: zero()?,
                scale: value,
                exponent: 3
            }
            .integral_at(8),
            Err(RealError::Limit)
        );
    }
    for exponent in [0, 1] {
        assert_eq!(
            RayTail::Power {
                envelope: zero()?,
                scale: D::ONE,
                exponent
            }
            .integral_at(8),
            Err(RealError::Domain)
        );
    }
    for s in [D::ZERO, -D::ONE, D::NAN, D::INFINITY] {
        assert_eq!(
            RayTail::Power {
                envelope: zero()?,
                scale: s.clone(),
                exponent: 3
            }
            .integral_at(8),
            Err(RealError::Domain)
        );
        assert_eq!(
            RayTail::Exponential {
                envelope: zero()?,
                rate: s
            }
            .integral_at(8),
            Err(RealError::Domain)
        );
    }
    Ok(())
}
