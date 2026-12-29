//! Exact targets, panel budgets and contracts of adaptive Taylor integration.

use numkit::{
    Context, Decimal as D, Rational,
    real::{Bounds, RealError, RealSet, TaylorModel, TaylorStop, integrate_taylor},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn square(x: &TaylorModel) -> Result<TaylorModel, RealError> {
    x.mul(x)
}

#[test]
fn first_order_square_has_known_width_and_integral() -> Test {
    // On a panel of length d the unknown h² contributes [0,d³/4].
    // The widest-first rule yields equal panels at powers of two.
    let one_third = Rational::ONE.checked_div(&Rational::from_integer(3))?;
    let mut cx = Context::new(32)?;
    let mut previous: Option<Bounds> = None;
    for limit in [1, 2, 3, 4, 7, 8, 15, 16] {
        let mut calls = 0;
        let forward = integrate_taylor(&D::ZERO, &D::ONE, 1, 32, &D::ZERO, limit, |x| {
            calls += 1;
            square(x)
        })?;
        assert_eq!(calls, 2 * limit - 1);
        assert_eq!(forward.panels, limit);
        assert_eq!(forward.stop, TaylorStop::Budget);
        let (a, b) = forward.bounds.as_bounds();
        assert!(a.to_rational()? <= one_third && b.to_rational()? >= one_third);
        if limit.is_power_of_two() {
            let width = forward.bounds.width_with(&mut cx)?;
            assert_eq!(width * D::from(4 * limit * limit), D::ONE);
        }
        let reverse = integrate_taylor(&D::ONE, &D::ZERO, 1, 32, &D::ZERO, limit, square)?;
        assert_eq!(reverse.bounds, Bounds::new(-b, -a)?);
        if let Some(prior) = previous {
            assert!(prior.encloses(forward.bounds.clone()));
        }
        previous = Some(forward.bounds);
    }
    Ok(())
}

#[test]
fn stop_at_target_including_last_permitted_split() -> Test {
    for (width, panels) in [(D::new(25, 2), 1), (D::new(2, 2), 4), (D::new(1, 3), 16)] {
        let report = integrate_taylor(&D::ZERO, &D::ONE, 1, 32, &width, panels, square)?;
        assert_eq!(report.stop, TaylorStop::Target);
        assert_eq!(report.panels, panels);
    }
    let exact = integrate_taylor(&D::from(-3), &D::from(3), 2, 24, &D::ZERO, 5, square)?;
    assert_eq!(exact.stop, TaylorStop::Target);
    assert_eq!(exact.bounds, Bounds::singleton(D::from(18))?);
    Ok(())
}

#[test]
fn widest_integral_is_refined_first() -> Test {
    // At order one the right half has more uncertainty than the left.
    let mut centers = Vec::new();
    let run = integrate_taylor(&D::ZERO, &D::ONE, 1, 32, &D::ZERO, 3, |x| {
        centers.push(x.center().clone());
        square(&square(x)?)
    })?;
    let expected = [500, 250, 750, 625, 875].map(|c| D::new(c, 3));
    assert_eq!(centers, expected);
    assert_eq!(run.stop, TaylorStop::Budget);
    assert!(run.bounds.contains(D::new(2, 1)));
    Ok(())
}

#[test]
fn rounded_seed_can_extend_beyond_both_endpoints() -> Test {
    let a = D::new(111, 2);
    let b = D::new(112, 2);
    // At one digit the seed domain is [1,2]. Neither possible rounded
    // midpoint belongs to [1.11,1.12]. The exact panel width is 0.01.
    let one = integrate_taylor(&a, &b, 1, 1, &D::ZERO, 8, |x| x.constant(D::ONE))?;
    assert_eq!(one.bounds, Bounds::singleton(D::new(1, 2))?);
    let mut calls = 0;
    let stalled = integrate_taylor(&a, &b, 1, 1, &D::ZERO, 8, |x| {
        calls += 1;
        x.constant(D::new(15, 1))
    })?;
    assert_eq!(calls, 1);
    assert_eq!(stalled.stop, TaylorStop::Stalled);
    assert_eq!(stalled.bounds, Bounds::new(D::new(1, 2), D::new(2, 2))?);
    Ok(())
}

#[test]
fn retain_prior_information_when_local_bounds_widen() -> Test {
    let mut calls = 0;
    let run = integrate_taylor(&D::ZERO, &D::ONE, 1, 16, &D::ZERO, 2, |x| {
        calls += 1;
        let y = square(x)?;
        if calls == 1 {
            return Ok(y);
        }
        // Same integrand, with additional overestimation from a
        // cancellation that is exact only at the function level.
        let z = y.mul(&x.constant(D::from(100))?)?;
        y.add(&z.sub(&z)?)
    })?;
    assert_eq!(calls, 3);
    assert_eq!(run.stop, TaylorStop::Budget);
    assert_eq!(run.bounds, Bounds::new(D::new(25, 2), D::new(5, 1))?);
    Ok(())
}

#[test]
fn reject_unrelated_seeds_and_inconsistent_bounds() -> Test {
    let unit = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let other = unit.taylor(1, 16)?.ok_or(RealError::Domain)?;
    let wrong = integrate_taylor(&D::ZERO, &D::ONE, 1, 16, &D::ONE, 2, |_| Ok(other.clone()));
    assert_eq!(wrong, Err(RealError::Domain));
    let mut calls = 0;
    let inconsistent = integrate_taylor(&D::ZERO, &D::ONE, 1, 16, &D::ZERO, 2, |x| {
        calls += 1;
        if calls == 1 {
            square(x)
        } else {
            x.constant(D::ONE)
        }
    });
    assert_eq!(inconsistent, Err(RealError::Domain));
    let failure = integrate_taylor(&D::ZERO, &D::ONE, 1, 16, &D::ZERO, 2, |x| {
        if x.center() == &D::new(75, 2) {
            Err(RealError::Unresolved)
        } else {
            square(x)
        }
    });
    assert_eq!(failure, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn validate_before_zero_length_shortcut() -> Test {
    let unused = |_: &TaylorModel| Err(RealError::Unresolved);
    let zero = integrate_taylor(&D::ONE, &D::ONE, 17, 4097, &D::ZERO, 256, unused)?;
    assert_eq!(zero.bounds, Bounds::singleton(D::ZERO)?);
    assert_eq!(zero.stop, TaylorStop::Target);
    assert_eq!(zero.panels, 0);
    for (order, p, count) in [
        (0, 1, 1),
        ((i32::MAX as usize) / 2 + 1, 1, 1),
        (usize::MAX, 1, 1),
        (1, 0, 1),
        (1, Context::MAX_PRECISION + 1, 1),
        (1, usize::MAX, 1),
        (1, 1, 0),
        (1, 1, 257),
    ] {
        let result = integrate_taylor(&D::ONE, &D::ONE, order, p, &D::ZERO, count, unused);
        assert_eq!(result, Err(RealError::Limit));
    }
    for bad in [D::INFINITY, -D::INFINITY, D::NAN] {
        let result = integrate_taylor(&bad, &bad, 1, 1, &D::ZERO, 1, unused);
        assert_eq!(result, Err(RealError::Domain));
    }
    for bad in [-D::ONE, D::INFINITY, D::NAN] {
        let result = integrate_taylor(&D::ZERO, &D::ZERO, 1, 1, &bad, 1, unused);
        assert_eq!(result, Err(RealError::Domain));
    }
    Ok(())
}
