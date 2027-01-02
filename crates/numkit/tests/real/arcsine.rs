//! Arcsine integrals from exact moments, alternating series and symmetry.
use numkit::{
    Context, Decimal as D,
    real::{
        ArcsineStop as Stop, Bounds, RealError, RealSet, TaylorModel,
        integrate_arcsine_tanh_sinh as integrate,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}

// Machin's identity and alternating rational terms. Successive partial
// sums bracket atan(1/q), with all arithmetic directed at 168 digits.
fn pi(cx: &mut Context) -> Result<Bounds, RealError> {
    let mut atan = |q: i32, n: i32| -> Result<Bounds, RealError> {
        let square = point(q * q)?;
        let mut power = point(1)?.div_with(&point(q)?, cx)?;
        let mut sum = power.clone();
        for k in 1..n {
            power = power.try_neg()?.div_with(&square, cx)?;
            sum = sum.add_with(&power.div_with(&point(2 * k + 1)?, cx)?, cx)?;
        }
        let next = power
            .try_neg()?
            .div_with(&square, cx)?
            .div_with(&point(2 * n + 1)?, cx)?;
        Ok(sum.clone().hull(sum.add_with(&next, cx)?))
    };
    let a = atan(5, 112)?;
    let b = atan(239, 34)?;
    Ok(point(16)?
        .mul_with(&a, cx)?
        .sub_with(&point(4)?.mul_with(&b, cx)?, cx)?)
}

#[test]
fn every_retained_power_and_its_reflection() -> Test {
    // ∫ x^k dμ = π binomial(2k,k) / 4^k, also true for (1−x)^k.
    let mut cx = Context::new(168)?;
    let mut reference = pi(&mut cx)?;
    for k in 0..=8 {
        if k != 0 {
            reference = reference
                .mul_with(&point(2 * k - 1)?, &mut cx)?
                .div_with(&point(2 * k)?, &mut cx)?;
        }
        for right in [false, true] {
            let r = integrate(8, 128, &D::new(1, 122), 0, |x| {
                if right {
                    x.constant(D::ONE)?.sub(x)?.powi(k)
                } else {
                    x.powi(k)
                }
            })?;
            assert_eq!((r.stop, r.splits, r.tail_splits), (Stop::Target, 0, 0));
            assert!(r.bounds.encloses(reference.clone()), "k={k} right={right}");
        }
    }
    Ok(())
}

#[test]
fn polynomial_signs_and_cancellation() -> Test {
    let mut cx = Context::new(168)?;
    let target = pi(&mut cx)?.div_with(&point(8)?, &mut cx)?;
    // g=x(1−x) has a negative quadratic remainder at order one.
    for sign in [1, -1] {
        let mut previous: Option<Bounds> = None;
        for budget in [0, 1, 2, 5, 12] {
            let mut calls = 0;
            let r = integrate(1, 16, &D::ZERO, budget, |x| {
                calls += 1;
                x.polynomial(&[D::from(-sign), D::from(sign), D::ZERO])
            })?;
            assert_eq!(r.stop, Stop::Budget);
            assert_eq!((r.splits, calls), (budget, 2 + 2 * budget));
            if budget > 0 {
                assert!(r.tail_splits >= 1);
            }
            if budget == 12 {
                assert!(r.tail_splits < r.splits);
            }
            if let Some(prior) = previous {
                assert!(prior.encloses(r.bounds.clone()));
            }
            assert!(r.bounds.encloses(target.mul_with(&point(sign)?, &mut cx)?));
            previous = Some(r.bounds);
        }
    }
    // Antisymmetry gives a zero integral across two nonzero halves.
    let r = integrate(1, 32, &D::new(1, 30), 0, |x| {
        x.add(x)?.sub(&x.constant(D::ONE)?)
    })?;
    assert_eq!(r.stop, Stop::Target);
    assert!(r.bounds.contains_zero());
    Ok(())
}

#[test]
fn rational_integrand_converges_to_pi_over_root_two() -> Test {
    // x = sin² θ followed by y = tan θ gives ∫₀^∞ 2/(1+2y²) dy.
    let mut cx = Context::new(168)?;
    let reference = pi(&mut cx)?.div_with(&point(2)?.sqrt_with(&mut cx)?, &mut cx)?;
    let target = D::new(1, 8);
    let mut calls = 0;
    let r = integrate(6, 24, &target, 32, |x| {
        calls += 1;
        x.add(&x.constant(D::ONE)?)?.recip()
    })?;
    assert_eq!(r.stop, Stop::Target);
    assert_eq!(calls, 2 * r.splits + 2);
    assert!(r.splits > r.tail_splits && r.tail_splits >= 2);
    assert!(r.bounds.encloses(reference));
    assert!(r.bounds.width_with(&mut cx)? <= target);
    Ok(())
}

#[test]
fn exponential_matches_independent_weighted_series() -> Test {
    // Integrating the series for exp(−x), successive terms have ratio
    // −(2k−1)/(2k²). The alternating terms decrease in magnitude.
    let mut cx = Context::new(168)?;
    let mut term = pi(&mut cx)?;
    let mut sum = term.clone();
    for k in 1..=38 {
        term = term
            .mul_with(&point(1 - 2 * k)?, &mut cx)?
            .div_with(&point(2 * k * k)?, &mut cx)?;
        sum = sum.add_with(&term, &mut cx)?;
    }
    let next = term
        .mul_with(&point(-77)?, &mut cx)?
        .div_with(&point(2 * 39 * 39)?, &mut cx)?;
    let reference = sum.clone().hull(sum.add_with(&next, &mut cx)?);
    let r = integrate(5, 24, &D::new(1, 8), 32, |x| {
        x.constant(D::ZERO)?.sub(x)?.exp()
    })?;
    assert_eq!(r.stop, Stop::Target);
    assert!(r.bounds.encloses(reference));
    Ok(())
}

#[test]
fn both_extreme_tails_keep_their_uncertainty() -> Test {
    // g=0. All models are exact zero except for the chosen tail,
    // where order-one cancellation keeps a nonzero signed remainder.
    // Even the t=6 tail must contribute to the final bounds.
    for right in [false, true] {
        let mut calls = 0;
        let r = integrate(1, 8, &D::ZERO, 16, |x| {
            calls += 1;
            let tail = if calls <= 2 {
                (calls == 2) == right
            } else {
                calls % 2 == 0
            };
            if tail {
                assert!(x.domain().contains(if right { D::ONE } else { D::ZERO }));
                let y = x.mul(x)?;
                y.sub(&y)
            } else {
                x.constant(D::ZERO)
            }
        })?;
        assert_eq!(
            (r.stop, r.splits, r.tail_splits, calls),
            (Stop::Stalled, 6, 6, 14)
        );
        let (a, b) = r.bounds.into_bounds();
        assert!(a < D::ZERO && b > D::ZERO);
        assert!(b < D::new(1, 130));
    }
    Ok(())
}

#[test]
fn no_mass_lost_or_duplicated_across_cuts() -> Test {
    let mut cx = Context::new(168)?;
    let exact = pi(&mut cx)?;
    for p in [1, 12, 24] {
        let mut calls = 0;
        let budget = if p == 1 { 128 } else { 16 };
        let r = integrate(1, p, &D::ZERO, budget, |x| {
            calls += 1;
            x.constant(D::ONE)
        })?;
        assert_eq!(
            (r.stop, r.splits, calls),
            (Stop::Budget, budget, 2 + 2 * budget)
        );
        assert!(r.bounds.encloses(exact.clone()));
        assert!(r.bounds.width_with(&mut cx)? <= D::new(1, p as i32 - 1));
    }
    Ok(())
}

#[test]
fn reject_seed_and_callback_contradictions() -> Test {
    let half = RealSet::from(Bounds::new(D::ZERO, D::new(5, 1))?);
    let other = half.taylor(1, 16)?.ok_or(RealError::Domain)?;
    assert_eq!(
        integrate(1, 16, &D::ZERO, 1, |_| Ok(other.clone())),
        Err(RealError::Domain)
    );
    let mut calls = 0;
    let disjoint = integrate(1, 16, &D::ZERO, 1, |x| {
        calls += 1;
        x.constant(D::from(calls))
    });
    assert_eq!(disjoint, Err(RealError::Domain));
    // The child ranges share 1/2 with both initial ranges, but their
    // weighted integrals cannot sum to the parent integral of x.
    let mut calls = 0;
    let inconsistent = integrate(1, 16, &D::ZERO, 1, |x| {
        calls += 1;
        if calls <= 2 {
            Ok(x.clone())
        } else {
            x.constant(D::new(5, 1))
        }
    });
    assert_eq!(calls, 4);
    assert_eq!(inconsistent, Err(RealError::Domain));
    let mut calls = 0;
    let later = integrate(1, 16, &D::ZERO, 1, |x| {
        calls += 1;
        if calls == 4 {
            Err(RealError::Unresolved)
        } else {
            x.constant(D::ONE)
        }
    });
    assert_eq!(later, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn limits_and_invalid_targets_precede_callbacks() -> Test {
    let unused = |_: &TaylorModel| Err(RealError::Unresolved);
    for (order, p, s) in [(0, 1, 1), (9, 1, 1), (1, 0, 1), (1, 129, 1), (1, 1, 129)] {
        assert_eq!(
            integrate(order, p, &D::ZERO, s, unused),
            Err(RealError::Limit)
        );
    }
    for target in [-D::ONE, D::INFINITY, D::NAN] {
        assert_eq!(integrate(1, 1, &target, 0, unused), Err(RealError::Domain));
    }
    let huge = "1".repeat(4097).parse::<D>()?;
    assert_eq!(integrate(1, 1, &huge, 0, unused), Err(RealError::Limit));
    Ok(())
}
