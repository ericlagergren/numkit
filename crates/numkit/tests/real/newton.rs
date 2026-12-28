//! Interval Newton certificates and deliberate failure to certify.
use numkit::{
    Context, ConversionError, Decimal,
    real::{
        Bounds,
        NewtonOutcome::{Certified, Excluded, Unresolved},
        NewtonStop, RealError, RealSet, SetImage, interval_newton,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn interval(a: i32, b: i32) -> Result<Bounds, ConversionError> {
    Bounds::new(Decimal::from(a), Decimal::from(b))
}

fn cos_minus_x(x: &Bounds, mut cx: Context) -> Result<Bounds, RealError> {
    let SetImage::Defined(cos) = RealSet::from(x.clone()).cos_at(cx.precision())? else {
        return Err(RealError::Unresolved);
    };
    Ok(cos.sub_with(x, &mut cx)?)
}

fn slope(x: &Bounds, mut cx: Context) -> Result<Bounds, RealError> {
    let SetImage::Defined(sin) = RealSet::from(x.clone()).sin_at(cx.precision())? else {
        return Err(RealError::Unresolved);
    };
    Ok(sin.try_neg()?.sub_with(&interval(1, 1)?, &mut cx)?)
}

#[test]
fn cosine_fixed_point() -> Test {
    // Independent Arb signs at adjacent 80-place decimals. See EVIDENCE.md.
    let bracket = Bounds::new(
        "0.73908513321516064165531208767387340401341175890075746496568063577328465488354759"
            .parse()?,
        "0.73908513321516064165531208767387340401341175890075746496568063577328465488354760"
            .parse()?,
    )?;
    for (p, d) in [(16, 10), (34, 27), (64, 55)] {
        let tolerance = Decimal::new(1, d);
        let report = interval_newton(&interval(0, 1)?, p, &tolerance, 10, cos_minus_x, slope)?;
        assert_eq!(report.stop, NewtonStop::Tolerance);
        let Certified(root) = report.outcome else {
            return Err("missing unique root".into());
        };
        assert!(root.encloses(bracket.clone()));
        assert!(root.width_with(&mut Context::new(p)?)? <= tolerance);
    }
    Ok(())
}

#[test]
fn certificate_survives_budget_and_precision_stops() -> Test {
    let domain = interval(0, 1)?;
    for (steps, stop) in [(1, NewtonStop::Limit), (40, NewtonStop::Stalled)] {
        let mut calls = 0;
        let mut derivatives = 0;
        let report = interval_newton(
            &domain,
            8,
            &Decimal::ZERO,
            steps,
            |x, cx| {
                calls += 1;
                cos_minus_x(x, cx)
            },
            |x, cx| {
                derivatives += 1;
                slope(x, cx)
            },
        )?;
        assert_eq!(report.stop, stop);
        assert_eq!(calls, 2 * report.steps);
        assert_eq!(derivatives, report.steps);
        assert!(matches!(report.outcome, Certified(x) if !x.is_singleton()));
    }
    let report = interval_newton(
        &domain,
        8,
        &Decimal::ONE,
        0,
        |_, _| Err(RealError::Domain),
        |_, _| Err(RealError::Domain),
    )?;
    assert_eq!(report.steps, 0);
    assert_eq!(report.stop, NewtonStop::Limit);
    assert_eq!(report.outcome, Unresolved(domain));
    Ok(())
}

#[test]
fn derivative_touching_zero_and_exclusions() -> Test {
    let domain = interval(-1, 1)?;
    for k in [0, 1] {
        // x²-k may have one multiple root or two different roots.
        let report = interval_newton(
            &domain,
            12,
            &Decimal::from(3),
            4,
            |x, mut cx| {
                Ok(x.square_with(&mut cx)?
                    .sub_with(&interval(k, k)?, &mut cx)?)
            },
            |x, mut cx| Ok(x.add_with(x, &mut cx)?),
        )?;
        assert_eq!(report.outcome, Unresolved(domain.clone()));
        assert_eq!(report.stop, NewtonStop::DerivativeContainsZero);
    }
    let report = interval_newton(
        &domain,
        12,
        &Decimal::ZERO,
        4,
        |x, mut cx| {
            Ok(x.square_with(&mut cx)?
                .add_with(&interval(1, 1)?, &mut cx)?)
        },
        |_, _| Err(RealError::Domain),
    )?;
    assert_eq!(report.outcome, Excluded);
    assert_eq!(report.stop, NewtonStop::RangeExcludesZero);

    // f(x) = x - 2. The broad initial range includes zero, but N = {2}.
    let report = interval_newton(
        &domain,
        12,
        &Decimal::ZERO,
        4,
        |x, mut cx| {
            if x.is_singleton() {
                Ok(x.sub_with(&interval(2, 2)?, &mut cx)?)
            } else {
                Ok(interval(-3, 0)?)
            }
        },
        |_, _| Ok(interval(1, 1)?),
    )?;
    assert_eq!(report.outcome, Excluded);
    assert_eq!(report.stop, NewtonStop::Disjoint);
    Ok(())
}

#[test]
fn a_singleton_intersection_is_not_a_certificate() -> Test {
    // Valid loose bounds for x-2 on [0,1]. The first Newton image
    // [1,2.5] touches the domain at 1, which is not a zero.
    let report = interval_newton(
        &interval(0, 1)?,
        12,
        &Decimal::ONE,
        5,
        |x, _| {
            if x.is_singleton() && x.contains(Decimal::new(5, 1)) {
                Ok(Bounds::new(Decimal::from(-2), Decimal::new(-5, 1))?)
            } else {
                Ok(interval(-2, 0)?)
            }
        },
        |_, _| Ok(interval(1, 1)?),
    )?;
    assert_eq!(report.stop, NewtonStop::Stalled);
    assert_eq!(report.outcome, Unresolved(interval(1, 1)?));
    assert_eq!(report.steps, 2);

    // With f(x) = x, a second step verifies the exact endpoint zero.
    let report = interval_newton(
        &interval(0, 1)?,
        12,
        &Decimal::ZERO,
        2,
        |x, _| Ok(x.clone()),
        |_, _| Ok(interval(1, 1)?),
    )?;
    assert_eq!(report.outcome, Certified(interval(0, 0)?));
    assert_eq!(report.steps, 2);
    assert_eq!(report.stop, NewtonStop::Tolerance);
    Ok(())
}

#[test]
fn midpoint_stays_inside_the_original_domain() -> Test {
    for (a, b, r) in [(1001, 1002, 1001), (1998, 1999, 1999)] {
        // The one-digit rounded means 1 and 2 both lie outside.
        let domain = Bounds::new(Decimal::new(a, 3), Decimal::new(b, 3))?;
        let root = Bounds::singleton(Decimal::new(r, 3))?;
        let report = interval_newton(
            &domain,
            1,
            &Decimal::ZERO,
            1,
            |x, mut cx| {
                assert!(domain.encloses(x.clone()));
                Ok(x.sub_with(&root, &mut cx)?)
            },
            |_, _| Ok(interval(1, 1)?),
        )?;
        assert_eq!(report.outcome, Certified(root));
        assert_eq!(report.stop, NewtonStop::Tolerance);
    }
    Ok(())
}

#[test]
fn width_alone_never_proves_existence() -> Test {
    // The one-digit midpoint of [0.3,0.4] rounds to 0.4. Computing
    // 3x-1 there encloses [0,1], so the Newton image covers the domain.
    let domain = Bounds::new(Decimal::new(3, 1), Decimal::new(4, 1))?;
    let solve = |p| {
        interval_newton(
            &domain,
            p,
            &Decimal::ONE,
            3,
            |x, mut cx| {
                Ok(x.mul_with(&interval(3, 3)?, &mut cx)?
                    .sub_with(&interval(1, 1)?, &mut cx)?)
            },
            |_, _| Ok(interval(3, 3)?),
        )
    };
    let report = solve(1)?;
    assert_eq!(report.stop, NewtonStop::Stalled);
    assert_eq!(report.outcome, Unresolved(domain.clone()));
    let finer = solve(16)?;
    assert_eq!(finer.stop, NewtonStop::Tolerance);
    assert!(matches!(finer.outcome, Certified(_)));
    Ok(())
}

#[test]
fn invalid_requests_and_conflicting_callbacks() -> Test {
    let domain = interval(0, 1)?;
    for (p, t, err) in [
        (0, Decimal::ZERO, RealError::Limit),
        (1, -Decimal::ONE, ConversionError::Invalid.into()),
        (8, Decimal::INFINITY, ConversionError::NonFinite.into()),
    ] {
        assert_eq!(
            interval_newton(&domain, p, &t, 1, cos_minus_x, slope),
            Err(err)
        );
    }
    assert_eq!(
        interval_newton(
            &domain,
            16,
            &Decimal::ZERO,
            1,
            |_, _| Err(RealError::Unresolved),
            slope,
        ),
        Err(RealError::Unresolved)
    );
    assert_eq!(
        interval_newton(
            &domain,
            8,
            &Decimal::ZERO,
            2,
            |x, _| Ok(if x.is_singleton() {
                interval(2, 2)?
            } else {
                interval(-1, 1)?
            }),
            |_, _| Ok(interval(1, 1)?),
        ),
        Err(ConversionError::Invalid.into())
    );
    let mut count = 0;
    assert_eq!(
        interval_newton(
            &domain,
            16,
            &Decimal::ZERO,
            2,
            |x, cx| {
                count += 1;
                if count == 3 {
                    Ok(interval(1, 2)?)
                } else {
                    cos_minus_x(x, cx)
                }
            },
            slope,
        ),
        Err(ConversionError::Invalid.into())
    );
    Ok(())
}
