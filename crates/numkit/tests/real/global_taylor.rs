//! Local Taylor bounds and feasible point enclosures.
use core::cell::Cell;

use numkit::{
    Context, Decimal as D,
    real::{
        Bounds, RealError, RealSet, TaylorModel,
        global::{Stop, minimize_taylor},
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}

fn quadratic(x: &TaylorModel) -> Result<TaylorModel, RealError> {
    x.mul(x)?.sub(x)
}

#[test]
fn bernstein_enforces_the_shared_displacement() -> Test {
    let d = span(1, 3)?;
    let mut cx = Context::new(16)?;
    let interval = d.square_with(&mut cx)?.sub_with(&d, &mut cx)?;
    assert_eq!(interval, span(-2, 8)?);
    let x = RealSet::from(d.clone())
        .taylor(2, 16)?
        .ok_or(RealError::Domain)?;
    assert_eq!(quadratic(&x)?.range()?, span(-1, 6)?);
    let r = minimize_taylor(&d, 2, 16, &D::ZERO, 0, quadratic)?;
    assert_eq!((r.stop, r.splits, r.point), (Stop::Target, 0, [D::ONE]));
    assert_eq!(r.minimum, point(0)?);
    assert_eq!(r.value, point(0)?);
    Ok(())
}

#[test]
fn rebuilding_the_witness_can_remove_the_entire_gap() -> Test {
    // x²−x is −1/4 + h². At order one the entire square is in
    // the uniform remainder. Its upper endpoint survives restriction.
    let d = span(0, 1)?;
    let x = RealSet::from(d.clone())
        .taylor(1, 16)?
        .ok_or(RealError::Domain)?;
    let half = D::new(5, 1);
    let optimum = D::new(-25, 2);
    let restricted = quadratic(&x)?.range_on(&point(half.clone())?)?;
    assert_eq!(restricted, span(optimum.clone(), 0)?);
    let calls = Cell::new(0);
    let r = minimize_taylor(&d, 1, 16, &D::ZERO, 0, |x| {
        calls.set(calls.get() + 1);
        quadratic(x)
    })?;
    assert_eq!(calls.get(), 4);
    assert_eq!((r.stop, r.point, r.gap), (Stop::Target, [half], D::ZERO));
    assert_eq!(r.minimum, point(optimum)?);
    Ok(())
}

#[test]
fn signed_remainders_and_narrower_child_models() -> Test {
    // On [0,a] the linear prefix of x² has minimum −a²/4.
    // At each split only the leftmost child keeps that negative bound.
    let d = span(0, 2)?;
    for (s, gap) in [D::ONE, D::new(25, 2), D::new(625, 4), D::new(15625, 6)]
        .into_iter()
        .enumerate()
    {
        let calls = Cell::new(0);
        let r = minimize_taylor(&d, 1, 16, &D::ZERO, s, |x| {
            calls.set(calls.get() + 1);
            x.mul(x)
        })?;
        assert_eq!(calls.get(), r.box_evaluations + r.point_evaluations);
        assert_eq!(calls.get(), 4 * s + 4);
        assert_eq!((r.stop, r.splits, r.point), (Stop::Budget, s, [D::ZERO]));
        assert_eq!(r.minimum, span(-&gap, 0)?);
        assert_eq!(r.gap, gap);
    }
    // For −x² the negative remainder [−1,0] is essential to cover
    // f(2)=−4. The linear prefix alone stops at −3.
    let r = minimize_taylor(&d, 1, 16, &D::ZERO, 0, |x| {
        x.constant(D::ZERO)?.sub(&x.mul(x)?)
    })?;
    assert_eq!((r.stop, r.point), (Stop::Target, [D::from(2)]));
    assert_eq!(r.minimum, point(-4)?);
    Ok(())
}

#[test]
fn equal_wells_and_inexact_stationary_point() -> Test {
    // Both child centers reach the minimum of (x²−1)². Keep the first.
    let d = span(-2, 2)?;
    let coeffs = [1, 0, -2, 0, 1].map(D::from);
    let r = minimize_taylor(&d, 4, 24, &D::ZERO, 1, |x| x.polynomial(&coeffs))?;
    assert_eq!(r.point, [-D::ONE]);
    assert_eq!(r.value, point(0)?);
    assert!(r.minimum.contains(D::ZERO));

    // (3x−1)² can approach zero but cannot attain it at any Decimal.
    let d = span(0, 1)?;
    let target = D::new(1, 6);
    let mut prior = span(-10, 10)?;
    for budget in [0, 1, 2, 5, 20] {
        let r = minimize_taylor(&d, 2, 36, &target, budget, |x| {
            x.polynomial(&[D::from(9), D::from(-6), D::ONE])
        })?;
        assert!(prior.encloses(r.minimum.clone()) && r.minimum.contains(D::ZERO));
        let [x] = r.point;
        let t = x * D::from(3) - D::ONE;
        let f = &t * &t;
        assert!(f > D::ZERO && f <= r.gap);
        assert!(r.value.contains(f));
        prior = r.minimum;
        if budget == 20 {
            assert_eq!(r.stop, Stop::Target);
            assert!(r.gap <= target);
        }
    }
    Ok(())
}

#[test]
fn analytic_minima_inside_the_interval() -> Test {
    // exp(x)−2x has a unique minimizer at ln(2).
    let target = D::new(1, 6);
    let r = minimize_taylor(&span(0, 1)?, 4, 20, &target, 20, |x| {
        x.exp()?.sub(&x.add(x)?)
    })?;
    assert_eq!(r.stop, Stop::Target);
    let mut cx = Context::new(45)?;
    let two = point(2)?;
    let optimum = two.sub_with(&two.ln_with(&mut cx)?.mul_with(&two, &mut cx)?, &mut cx)?;
    assert!(r.minimum.encloses(optimum));
    let [x] = r.point;
    let v = point(x)?;
    let f = v
        .exp_with(&mut cx)?
        .sub_with(&v.mul_with(&two, &mut cx)?, &mut cx)?;
    assert!(r.value.encloses(f));

    let r = minimize_taylor(&span(-4, 4)?, 6, 20, &target, 28, TaylorModel::sin)?;
    assert_eq!(r.stop, Stop::Target);
    assert!(r.minimum.contains(-D::ONE));
    let [x] = r.point;
    assert!(D::from(-2) < x && x < -D::ONE);
    Ok(())
}

#[test]
fn clipped_probes_and_exact_singletons() -> Test {
    let a = D::new(111, 2);
    let b = D::new(112, 2);
    let d = span(a.clone(), b)?;
    let r = minimize_taylor(&d, 1, 1, &D::ZERO, 8, |x| {
        assert_eq!(x.domain(), &span(1, 2)?);
        Ok(x.clone())
    })?;
    assert_eq!(
        (r.stop, r.splits, r.point_evaluations),
        (Stop::Stalled, 0, 2)
    );
    assert_eq!(&r.point, core::array::from_ref(&a));
    assert!(r.minimum.contains(a.clone()));
    let r = minimize_taylor(&point(a)?, 16, 512, &D::ZERO, 256, |x| x.sub(x))?;
    assert_eq!(
        (r.stop, r.box_evaluations, r.point_evaluations),
        (Stop::Target, 1, 1)
    );
    assert_eq!(r.minimum, point(0)?);
    Ok(())
}

#[test]
fn require_shared_seeds_and_consistent_ranges() -> Test {
    let d = span(0, 1)?;
    let other = RealSet::from(d.clone())
        .taylor(1, 16)?
        .ok_or(RealError::Domain)?;
    assert_eq!(
        minimize_taylor(&d, 1, 16, &D::ZERO, 8, |_| Ok(other.clone())),
        Err(RealError::Domain)
    );
    // The root range is [0,1]. No sampled value can be 2.
    let wrong = minimize_taylor(&d, 1, 16, &D::ZERO, 8, |x| {
        if x.domain().is_singleton() {
            x.constant(D::from(2))
        } else {
            Ok(x.clone())
        }
    });
    assert_eq!(wrong, Err(RealError::Domain));
    // Error in a later child, after a complete initial enclosure.
    let failed = minimize_taylor(&d, 1, 16, &D::ZERO, 8, |x| {
        if x.center() == &D::new(25, 2) {
            Err(RealError::Unresolved)
        } else {
            x.mul(x)
        }
    });
    assert_eq!(failed, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn validate_work_before_model_construction() -> Test {
    let d = point(0)?;
    let unused = |_: &TaylorModel| Err(RealError::Unresolved);
    for (order, precision, splits) in [
        (0, 1, 1),
        ((i32::MAX as usize) / 2 + 1, 1, 1),
        (usize::MAX, 1, 1),
        (1, 0, 1),
        (1, Context::MAX_PRECISION + 1, 1),
        (1, usize::MAX, 1),
        (1, 1, usize::MAX),
    ] {
        assert_eq!(
            minimize_taylor(&d, order, precision, &D::ZERO, splits, unused),
            Err(RealError::Limit)
        );
    }
    for target in [-D::ONE, D::INFINITY, D::NAN] {
        assert_eq!(
            minimize_taylor(&d, 1, 1, &target, 0, unused),
            Err(RealError::Domain)
        );
    }
    let giant = point("1".repeat(4097).parse::<D>()?)?;
    let r = minimize_taylor(&giant, 1, 4097, &D::ZERO, 0, |x| x.constant(D::ONE))?;
    assert_eq!(r.minimum, point(1)?);
    Ok(())
}

#[test]
fn order_17_and_precision_4097_at_subdivision_endpoint_with_cancellation() -> Test {
    // Expand (10^4096) * (x - 1)^2 + (x - 1)^17 in monomial form in x on [0, 4].
    // On [0, 4], u = x - 1 lies in [-1, 3], where f'(1 + u) = u(2*10^4096 + 17*u^15)
    // has the sign of u, so the unique global minimum is 0 at x = 1.
    // The root midpoint is 2; the first split produces [0, 2] and [2, 4], and
    // subsequent subdivision puts x = 1 at the shared endpoint of [0, 1] and [1, 2].
    // Representing coefficients such as 10^4096 + 1 requires 4,097 digits.
    let scale = D::from_parts(false, 1u8.into(), 4096)?;
    let mut coeffs = vec![D::ZERO; 18];
    // (x - 1)^17 = sum_{j=0}^{17} (-1)^j binom(17, j) x^{17 - j}.
    let mut binom = 1i64;
    for (j, slot) in coeffs.iter_mut().enumerate() {
        let sign = if j % 2 == 0 { 1 } else { -1 };
        *slot = D::from(sign * binom);
        if j < 17 {
            binom = binom * (17 - j as i64) / (j as i64 + 1);
        }
    }
    // Add scale * (x^2 - 2x + 1) to degrees 2, 1, 0 (indices 15, 16, 17).
    coeffs[15] = &coeffs[15] + &scale;
    coeffs[16] = &coeffs[16] - &(D::from(2) * &scale);
    coeffs[17] = &coeffs[17] + &scale;

    let domain = span(0, 4)?;
    let tight_target = D::from(1);
    let r = minimize_taylor(&domain, 17, 4097, &tight_target, 16, |x| {
        x.polynomial(&coeffs)
    })?;
    assert_eq!(r.stop, Stop::Target);
    assert_eq!(r.point, [D::ONE]);
    assert!(r.minimum.contains(D::ZERO));
    assert!(r.gap <= tight_target);

    // Also verify order 17 on a degree-17 polynomial with a non-dyadic interior minimum
    // on [0, 3]: Q(x) = (x - 1)^2 * (x^15 + 2) + 3 has unique global minimum 3 at x = 1.
    let mut q_coeffs = vec![D::ZERO; 18];
    // (x^2 - 2x + 1)(x^15 + 2) + 3 = x^17 - 2x^16 + x^15 + 2x^2 - 4x + 5.
    q_coeffs[0] = D::ONE;
    q_coeffs[1] = D::from(-2);
    q_coeffs[2] = D::ONE;
    q_coeffs[15] = D::from(2);
    q_coeffs[16] = D::from(-4);
    q_coeffs[17] = D::from(5);
    let d_nondyadic = span(0, 3)?;
    let loose = D::from(1);
    let r_loose = minimize_taylor(&d_nondyadic, 17, 4097, &loose, 20, |x| {
        x.polynomial(&q_coeffs)
    })?;
    assert_eq!(r_loose.stop, Stop::Target);
    assert!(r_loose.gap <= loose);
    assert!(r_loose.minimum.contains(D::from(3)));

    let tight = D::new(1, 4);
    let r_tight = minimize_taylor(&d_nondyadic, 17, 4097, &tight, 20, |x| {
        x.polynomial(&q_coeffs)
    })?;
    assert_eq!(r_tight.stop, Stop::Target);
    assert!(r_tight.gap <= tight);
    assert!(r_tight.minimum.contains(D::from(3)));
    // Tighter caller tolerance must force additional refinement and strictly reduce the gap.
    assert!(r_tight.splits > r_loose.splits);
    assert!(r_tight.gap < r_loose.gap);
    Ok(())
}

#[test]
fn preserves_high_precision_caller_tolerance_and_order_above_64() -> Test {
    // Tolerance with 4,097+ significant digits must be preserved verbatim.
    let explicit_4097 = "1e-4090".parse::<D>()?
        + &format!("0.{}{}", "0".repeat(4100), "1".repeat(4097)).parse::<D>()?;
    assert!(explicit_4097.precision() >= 4097);

    let obj = |x: &TaylorModel| {
        let three_x = x.mul(&x.constant(D::from(3))?)?;
        let d = three_x.sub(&x.constant(D::ONE)?)?;
        d.mul(&d)
    };
    let loose = D::new(1, 1);
    let r_loose = minimize_taylor(&span(0, 1)?, 17, 4097, &loose, 3, obj)?;
    assert_eq!(r_loose.stop, Stop::Target);
    assert!(r_loose.gap <= loose);

    // (x - 1/3)^2 on [0, 1] cannot attain 0 at any finite decimal; a tight
    // 4,097-digit target must not be rejected or weakened to a coarser stop.
    let r = minimize_taylor(&span(0, 1)?, 17, 4097, &explicit_4097, 3, obj)?;
    assert_eq!(r.stop, Stop::Budget);
    assert!(r.gap > explicit_4097);
    assert!(r.gap < r_loose.gap);
    assert!(r.splits > r_loose.splits);
    assert!(r.minimum.contains(D::ZERO));

    // Order 65 exceeds the former Bernstein degree-64 ceiling.
    let r65 = minimize_taylor(&span(0, 2)?, 65, 32, &D::ZERO, 0, |x| {
        let d = x.sub(&x.constant(D::ONE)?)?;
        d.mul(&d)
    })?;
    assert_eq!(r65.stop, Stop::Target);
    assert_eq!(r65.point, [D::ONE]);
    assert_eq!(r65.minimum, point(0)?);
    Ok(())
}
