//! Taylor tangents around poles, nonlinear arguments and asymptotes.

use numkit::{Decimal as D, Rational};
use numkit_real::{Bounds, RealError, RealSet, TaylorModel};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn seed(a: D, b: D, order: usize, p: usize) -> Result<TaylorModel> {
    Ok(RealSet::from(Bounds::new(a, b)?)
        .taylor(order, p)?
        .ok_or(RealError::Domain)?)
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

#[test]
fn exact_coefficients_and_linear_cancellation() -> Result {
    let r = D::new(125, 3);
    let x = seed(-&r, r, 16, 32)?;
    let odd = [
        (1, 1),
        (1, 3),
        (2, 15),
        (17, 315),
        (62, 2835),
        (1382, 155925),
    ];
    for (f, sign) in [(x.tan()?, 1), (x.tanh()?, -1)] {
        for (j, (numerator, denominator)) in odd.into_iter().enumerate() {
            let a = if j % 2 == 0 {
                numerator
            } else {
                numerator * sign
            };
            let d = Rational::from_integer(denominator);
            let expected = Rational::from_integer(a).checked_div(&d)?;
            let even = &f.coefficients()[2 * j];
            assert!(even.is_singleton() && even.contains_zero());
            let (lo, hi) = f.coefficients()[2 * j + 1].as_bounds();
            assert!(lo.to_rational()? <= expected && hi.to_rational()? >= expected);
        }
        let limit = D::new(1, 3);
        assert!(Bounds::new(-&limit, limit)?.encloses(f.sub(&x)?.range()?));
    }
    Ok(())
}

#[test]
fn monotone_branches_include_discarded_terms() -> Result {
    for n in [1, 2, 8] {
        let x = seed(-D::ONE, D::ONE, n, 32)?;
        let square = x.mul(&x)?;
        let end = Bounds::singleton(D::ONE)?;
        let center = Bounds::singleton(D::ZERO)?;
        let first = square.tan()?.range_on(&end)?;
        assert!(first.encloses(reference("tan_one")?));
        let shift = square.mul(&x.constant(D::new(125, 3))?)?;
        let second = x.constant(D::from(2))?.add(&shift)?;
        assert!(
            second
                .tan()?
                .range_on(&center)?
                .encloses(reference("tan_two")?)
        );
        let positive = x.constant(D::from(15))?.add(&shift)?;
        let negative = x.constant(D::ZERO)?.sub(&positive)?;
        let expected = reference("tanh_positive")?;
        let forward = positive.tanh()?.range_on(&center)?;
        let reverse = negative.tanh()?.range_on(&center)?;
        assert!(forward.encloses(expected.clone()));
        assert!(reverse.encloses(expected.try_neg()?));
    }
    Ok(())
}

#[test]
fn reject_one_or_two_possible_poles() -> Result {
    // On [−4,4] both endpoint cosines are negative, but the interval
    // contains poles at both −π/2 and π/2.
    for (a, b) in [(1, 2), (-2, -1), (-4, 4)] {
        let x = seed(D::from(a), D::from(b), 4, 32)?;
        assert_eq!(x.tan().err(), Some(RealError::Unresolved));
    }
    let (lo, hi) = reference("asin_one")?.into_bounds();
    let tiny = seed(lo, hi, 2, 150)?;
    assert_eq!(tiny.tan().err(), Some(RealError::Unresolved));
    let x = seed(-D::ONE, D::ONE, 1, 32)?;
    let shifted = x.mul(&x)?.add(&x.constant(D::ONE)?)?;
    assert_eq!(shifted.tan().err(), Some(RealError::Unresolved));
    let huge = x.constant(D::new(3, -9))?;
    assert_eq!(huge.tan().err(), Some(RealError::Limit));
    Ok(())
}

#[test]
fn certified_sides_very_close_to_a_pole() -> Result {
    let left = D::new(157_079_632_679, 11);
    let right = D::new(157_079_632_680, 11);
    let h = D::new(1, 13);
    let before = seed(&left - &h, left, 4, 32)?.tan()?.range()?;
    let after = seed(right.clone(), right + &h, 4, 32)?.tan()?.range()?;
    let small = D::new(1, -11);
    let large = D::new(3, -11);
    assert!(before.as_bounds().0 > &small && before.as_bounds().1 < &large);
    assert!(after.as_bounds().0 > &-large && after.as_bounds().1 < &-small);
    Ok(())
}

#[test]
fn large_hyperbolic_ranges_keep_the_signed_error() -> Result {
    let r = D::new(1, 1);
    let x = seed(-&r, r, 16, 24)?;
    let unit = x.constant(D::ONE)?.add(&x)?;
    let huge = unit.mul(&x.constant(D::new(1, -800))?)?;
    let opposite = x.constant(D::ZERO)?.sub(&huge)?;
    let positive = huge.tanh()?;
    let negative = opposite.tanh()?;
    assert_eq!(positive.coefficients()[0], Bounds::singleton(D::ONE)?);
    assert_eq!(negative.coefficients()[0], Bounds::singleton(-D::ONE)?);
    let error = D::new(2, 48);
    assert_eq!(positive.remainder(), &Bounds::new(-&error, D::ZERO)?);
    assert_eq!(negative.remainder(), &Bounds::new(D::ZERO, error)?);
    Ok(())
}
