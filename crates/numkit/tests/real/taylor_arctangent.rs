//! Independent arctangent checks on displaced and nonlinear Taylor models.

use numkit::{
    Decimal as D, Rational,
    real::{Bounds, RealError, RealSet, TaylorModel},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn seed(r: D, order: usize) -> Result<TaylorModel> {
    let x = RealSet::from(Bounds::new(-&r, r)?);
    Ok(x.taylor(order, 28)?.ok_or(RealError::Domain)?)
}

fn reference(name: &str) -> Result<Bounds> {
    for line in include_str!("reference-v1.txt").lines() {
        let mut row = line.split_whitespace();
        if row.next() == Some(name) && row.next() == Some("arb") {
            return Ok(Bounds::new(
                row.next().ok_or("lower")?.parse()?,
                row.next().ok_or("upper")?.parse()?,
            )?);
        }
    }
    Err(name.to_string().into())
}

// For z > 1, atan(z) = π/2 − atan(1/z). Bracket the small arctangent
// with rational alternating partial sums and π with the Arb fixture.
fn reciprocal_reference(z: &D, angle: &Bounds) -> Result {
    let (lo, hi) = reference("pi")?.into_bounds();
    let two = Rational::from_integer(2);
    let x = Rational::ONE.checked_div(&z.to_rational()?)?;
    let (mut lower, mut upper) = (Rational::ZERO, x.clone());
    if z < &D::new(1, -40) {
        let step = -(&x * &x);
        let mut term = x;
        for j in 1..=79 {
            term *= &step;
            let addend = term.checked_div(&Rational::from_integer(2 * j + 1))?;
            if j % 2 == 1 {
                lower = &upper + addend;
            } else {
                upper = &lower + addend;
            }
        }
    }
    let (a, b) = angle.as_bounds();
    assert!(a.to_rational()? <= lo.to_rational()?.checked_div(&two)? - upper);
    assert!(b.to_rational()? >= hi.to_rational()?.checked_div(&two)? - lower);
    Ok(())
}

#[test]
fn both_signs_and_recurrence_coefficients() -> Result {
    let r = D::new(125, 3);
    let x = seed(r.clone(), 8)?;
    let two = x.constant(D::from(2))?;
    let y = two.add(&x)?;
    let positive = y.atan()?;
    let negative = x.constant(D::ZERO)?.sub(&y)?.atan()?;
    // For atan(2+h), the first coefficients are 1/5, −2/25, 11/375, −6/625.
    let c = positive.coefficients();
    assert!(c[1].contains(D::new(2, 1)));
    assert!(c[2].contains(D::new(-8, 2)));
    let third = Rational::from_integer(11).checked_div(&Rational::from_integer(375))?;
    let (a, b) = c[3].as_bounds();
    assert!(a.to_rational()? <= third && b.to_rational()? >= third);
    assert!(c[4].contains(D::new(-96, 4)));
    for h in [-&r, D::ZERO, r] {
        let point = Bounds::singleton(h.clone())?;
        let z = D::from(2) + h;
        reciprocal_reference(&z, &positive.range_on(&point)?)?;
        reciprocal_reference(&z, &negative.range_on(&point)?.try_neg()?)?;
    }
    Ok(())
}

#[test]
fn nonlinear_input_crosses_zero_and_includes_discarded_powers() -> Result {
    for n in [1, 2, 5, 16] {
        let x = seed(D::ONE, n)?;
        let y = x.mul(&x)?.sub(&x.constant(D::new(25, 2))?)?;
        let f = y.atan()?;
        for (h, name) in [(D::ZERO, "atan_small"), (D::ONE, "atan_three_quarters")] {
            let value = f.range_on(&Bounds::singleton(h)?)?;
            assert!(value.encloses(reference(name)?));
        }
        for h in [D::new(-5, 1), D::new(5, 1)] {
            assert!(f.range_on(&Bounds::singleton(h)?)?.contains_zero());
        }
    }
    Ok(())
}

#[test]
fn large_centers_use_relative_displacements_and_the_whole_path() -> Result {
    let r = D::new(1, 2);
    let x = seed(r.clone(), 8)?;
    for exponent in [80, 800] {
        let scale = D::new(1, -exponent);
        let y = x
            .constant(scale.clone())?
            .mul(&x.add(&x.constant(D::ONE)?)?)?;
        let f = y.atan()?;
        let g = x.constant(D::ZERO)?.sub(&y)?.atan()?;
        let limit = D::new(2, 19);
        assert!(Bounds::new(-&limit, limit)?.encloses(f.remainder().clone()));
        for h in [-&r, D::ZERO, r.clone()] {
            let z = &scale * (D::ONE + &h);
            let point = Bounds::singleton(h)?;
            reciprocal_reference(&z, &f.range_on(&point)?)?;
            reciprocal_reference(&z, &g.range_on(&point)?.try_neg()?)?;
        }
        if exponent == 80 {
            let at_center = g.range_on(&Bounds::singleton(D::ZERO)?)?;
            assert!(at_center.encloses(reference("atan_large")?));
        }
    }
    Ok(())
}

#[test]
fn displacement_beyond_the_convergence_disk() -> Result {
    // A center of 2 with displacement [−3,3] reaches through zero.
    // The normalized displacement reaches ±1.5 and m = 2. The universal
    // bound is 2 × 1.5² / 2, including the negative side of the path.
    let x = seed(D::from(3), 1)?;
    let f = x.add(&x.constant(D::from(2))?)?.atan()?;
    let limit = D::new(225, 2);
    assert_eq!(f.remainder(), &Bounds::new(-&limit, limit)?);
    assert!(
        f.range_on(&Bounds::singleton(D::from(-2))?)?
            .contains_zero()
    );
    Ok(())
}

#[test]
fn tiny_shift_preserves_the_linear_dependency() -> Result {
    let r = D::new(1, 52);
    let x = seed(r.clone(), 3)?;
    let a = D::new(1, 50);
    let y = x.add(&x.constant(a.clone())?)?;
    let f = y.atan()?;
    let limit = D::new(1, 74);
    assert!(Bounds::new(-&limit, limit)?.encloses(f.sub(&y)?.range()?));
    for h in [-&r, D::ZERO, r] {
        let z = (&a + &h).to_rational()?;
        let cube = &z * &z * &z;
        let lower = &z - cube.checked_div(&Rational::from_integer(3))?;
        let angle = f.range_on(&Bounds::singleton(h)?)?;
        let (lo, hi) = angle.as_bounds();
        assert!(lo.to_rational()? <= lower && hi.to_rational()? >= z);
    }
    Ok(())
}
