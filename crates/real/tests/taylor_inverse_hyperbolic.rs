//! Rational references and domain checks for inverse hyperbolic Taylor models.

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_real::{Bounds, RealError, RealSet, TaylorModel};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn seed(r: D, order: usize, precision: usize) -> Test<TaylorModel> {
    let domain = RealSet::from(Bounds::new(-&r, r)?);
    Ok(domain.taylor(order, precision)?.ok_or(RealError::Domain)?)
}

// For integer d ≥ 2, ln((d+1)/(d−1)) = 2 atanh(1/d). Bound the
// positive tail after one hundred terms by 3/d^201.
fn logarithm(d: i128) -> Test<(Q, Q)> {
    let mut power = Q::ONE.checked_div(&Q::from_integer(d))?;
    let step = &power * &power;
    let mut sum = Q::ZERO;
    for k in 0..100 {
        sum += power.checked_div(&Q::from_integer(2 * k + 1))?;
        power *= &step;
    }
    sum *= Q::from_integer(2);
    let upper = &sum + power * Q::from_integer(3);
    Ok((sum, upper))
}

fn check(value: &Bounds, reference: &(Q, Q)) -> Test {
    let (lo, hi) = value.as_bounds();
    assert!(lo.to_rational()? <= reference.0);
    assert!(hi.to_rational()? >= reference.1);
    Ok(())
}

#[test]
fn exact_logarithm_identities_and_both_odd_signs() -> Test {
    let x = seed(D::ZERO, 3, 32)?;
    let two = logarithm(3)?;
    let four = (&two.0 + &two.0, &two.1 + &two.1);
    for (s, c, target) in [
        (D::new(75, 2), D::new(125, 2), &two),
        (D::new(1875, 3), D::new(2125, 3), &four),
    ] {
        check(&x.constant(s.clone())?.asinh()?.range()?, target)?;
        check(&x.constant(-s)?.asinh()?.range()?.try_neg()?, target)?;
        check(&x.constant(c)?.acosh()?.range()?, target)?;
    }
    let t = D::new(6, 1);
    check(&x.constant(t.clone())?.atanh()?.range()?, &two)?;
    check(&x.constant(-t)?.atanh()?.range()?.try_neg()?, &two)?;
    let half = x.constant(D::new(5, 1))?.atanh()?.range()?;
    let three = logarithm(2)?;
    check(&half.add_with(&half, &mut Context::new(32)?)?, &three)?;
    Ok(())
}

#[test]
fn full_displacement_includes_discarded_quadratic_terms() -> Test {
    let two = logarithm(3)?;
    for n in [1, 2, 5, 16] {
        let x = seed(D::ONE, n, 32)?;
        let square = x.mul(&x)?;
        let end = Bounds::singleton(D::ONE)?;
        let t = square.mul(&x.constant(D::new(6, 1))?)?;
        let s = square.mul(&x.constant(D::new(75, 2))?)?;
        let shift = square.mul(&x.constant(D::new(25, 2))?)?;
        let c = x.constant(D::new(15, 1))?.sub(&shift)?;
        check(&t.atanh()?.range_on(&end)?, &two)?;
        check(&s.asinh()?.range_on(&end)?, &two)?;
        check(&c.acosh()?.range_on(&end)?, &two)?;
    }
    Ok(())
}

#[test]
fn avoid_cancellation_for_tiny_arguments_and_near_one() -> Test {
    let x = seed(D::ZERO, 3, 82)?;
    let tiny = D::new(1, 90);
    let z = x.constant(tiny.clone())?;
    let mut cx = Context::new(82)?;
    for y in [z.asinh()?, z.atanh()?] {
        let interval = y.range()?;
        assert!(interval.contains(tiny.clone()));
        assert!(interval.as_bounds().0 > &D::ZERO);
        assert!(interval.width_with(&mut cx)? < D::new(1, 168));
    }
    let above: D = format!("1.{}1", "0".repeat(79)).parse()?;
    let angle = x.constant(above)?.acosh()?.range()?;
    assert!(angle.as_bounds().0 > &D::new(1, 40));
    assert!(angle.as_bounds().1 < &D::new(2, 40));
    assert!(angle.width_with(&mut cx)? < D::new(1, 115));
    let below: D = format!("0.{}", "9".repeat(80)).parse()?;
    let near = x.constant(below)?.atanh()?.range()?;
    assert!(near.as_bounds().0 > &D::from(92));
    assert!(near.as_bounds().1 < &D::from(93));
    Ok(())
}

#[test]
fn scale_large_centers_before_forming_derivative_squares() -> Test {
    // ln(2 × 10^800) = 2401 ln(2) + 800 ln(5/4). The differences
    // from asinh and acosh at 10^800 have magnitude below 10^−1600.
    let two = logarithm(3)?;
    let ratio = logarithm(9)?;
    let combine = |a: Q, b: Q| a * Q::from_integer(2401) + b * Q::from_integer(800);
    let margin = D::new(1, 100).to_rational()?;
    let target = (
        combine(two.0, ratio.0) - &margin,
        combine(two.1, ratio.1) + margin,
    );
    let x = seed(D::new(1, 3), 8, 40)?;
    let base = x.constant(D::new(1, -800))?;
    let y = base.mul(&x.add(&x.constant(D::ONE)?)?)?;
    let negative = x.constant(D::ZERO)?.sub(&y)?;
    let center = Bounds::singleton(D::ZERO)?;
    let mut cx = Context::new(40)?;
    for angle in [
        y.asinh()?.range_on(&center)?,
        y.acosh()?.range_on(&center)?,
        negative.asinh()?.range_on(&center)?.try_neg()?,
    ] {
        check(&angle, &target)?;
        assert!(angle.width_with(&mut cx)? < D::new(1, 22));
    }
    Ok(())
}

#[test]
fn distinguish_the_open_and_closed_boundaries() -> Test {
    let x = seed(D::ONE, 1, 24)?;
    let square = x.mul(&x)?;
    let one = x.constant(D::ONE)?;
    let inside = one.sub(&square)?;
    let outside = one.add(&square)?;
    for sign in [-D::ONE, D::ONE] {
        let multiplier = x.constant(sign)?;
        let valid_and_invalid = inside.mul(&multiplier)?;
        let invalid = outside.mul(&multiplier)?;
        assert_eq!(multiplier.atanh().err(), Some(RealError::Domain));
        assert_eq!(invalid.atanh().err(), Some(RealError::Domain));
        assert_eq!(valid_and_invalid.atanh().err(), Some(RealError::Unresolved));
    }
    let zero = Bounds::singleton(D::ZERO)?;
    assert_eq!(one.acosh()?.range()?, zero);
    let endpoint = outside.acosh()?;
    assert!(endpoint.coefficients().iter().all(|c| c == &zero));
    assert!(endpoint.remainder().contains_zero());
    assert!(endpoint.remainder().contains(D::ONE));
    assert_eq!(inside.acosh().err(), Some(RealError::Unresolved));
    assert_eq!(x.constant(D::ZERO)?.acosh().err(), Some(RealError::Domain));
    Ok(())
}
