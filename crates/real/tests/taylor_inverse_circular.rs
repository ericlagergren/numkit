//! Taylor arcsine and arccosine checked against independent Arb bounds.

use numkit::{Context, Decimal as D, Rational};
use numkit_real::{Bounds, RealError, RealSet, TaylorModel};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn seed(r: D, order: usize, p: usize) -> Result<TaylorModel> {
    let domain = RealSet::from(Bounds::new(-&r, r)?);
    Ok(domain.taylor(order, p)?.ok_or(RealError::Domain)?)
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
fn shared_series_and_retained_linear_dependency() -> Result {
    let x = seed(D::new(125, 3), 8, 32)?;
    let (s, c) = x.asin_acos()?;
    let (single_s, single_c) = (x.asin()?, x.acos()?);
    for (paired, single) in [(&s, single_s), (&c, single_c)] {
        assert_eq!(paired.coefficients(), single.coefficients());
        assert_eq!(paired.remainder(), single.remainder());
    }
    let coefficients = s.coefficients();
    assert_eq!(coefficients[1], Bounds::singleton(D::ONE)?);
    assert_eq!(coefficients[2], Bounds::singleton(D::ZERO)?);
    let sixth = Rational::ONE.checked_div(&Rational::from_integer(6))?;
    let (lo, hi) = coefficients[3].as_bounds();
    assert!(lo.to_rational()? <= sixth && hi.to_rational()? >= sixth);
    assert!(coefficients[5].contains(D::new(75, 3)));
    let sum = s.add(&c)?.range()?;
    let mut cx = Context::new(32)?;
    assert!(sum.encloses(reference("asin_one")?));
    assert!(sum.width_with(&mut cx)? < D::new(1, 6));
    Ok(())
}

#[test]
fn quadratic_inputs_include_truncated_terms_and_both_signs() -> Result {
    for n in [1, 2, 5, 16] {
        let x = seed(D::ONE, n, 32)?;
        let y = x.mul(&x)?.sub(&x.constant(D::new(5, 1))?)?;
        let (s, c) = y.asin_acos()?;
        let left = Bounds::singleton(D::ZERO)?;
        let right = Bounds::singleton(D::ONE)?;
        let half = reference("asin_half")?;
        assert!(s.range_on(&right)?.encloses(half.clone()));
        assert!(s.range_on(&left)?.encloses(half.try_neg()?));
        assert!(
            c.range_on(&left)?
                .encloses(reference("acos_negative_half")?)
        );
    }
    Ok(())
}

#[test]
fn arccosine_preserves_tiny_positive_angles() -> Result {
    let x = seed(D::ZERO, 4, 80)?;
    let below_one = |n| format!("0.{}", "9".repeat(n)).parse::<D>();
    let edge = below_one(36)?;
    let near = x.constant(edge.clone())?.acos()?.range()?;
    assert!(near.encloses(reference("acos_edge")?));
    let negative = x.constant(-edge)?.asin()?.range()?;
    assert!(negative.encloses(reference("asin_edge")?));

    // The argument is exact at 80 digits. Subtraction from a rounded
    // π/2 could lose about forty digits here.
    let small = x.constant(below_one(80)?)?;
    let (_, c) = small.asin_acos()?;
    let range = c.range()?;
    let mut cx = Context::new(80)?;
    assert!(range.as_bounds().0 > &D::new(1, 40));
    assert!(range.as_bounds().1 < &D::new(2, 40));
    assert!(range.width_with(&mut cx)? < D::new(1, 115));
    Ok(())
}

#[test]
fn endpoints_use_the_full_validated_range() -> Result {
    let x = seed(D::ONE, 1, 24)?;
    // At order one, the entire x² is in the remainder.
    let square = x.mul(&x)?;
    let (s, c) = square.asin_acos()?;
    let zero = Bounds::singleton(D::ZERO)?;
    for f in [s, c] {
        assert!(f.coefficients().iter().all(|t| t == &zero));
        assert!(f.remainder().contains_zero());
        assert!(f.remainder().encloses(reference("asin_one")?));
    }
    let negative = x.constant(D::ZERO)?.sub(&square)?;
    let f = negative.acos()?;
    assert!(f.remainder().encloses(reference("pi")?));
    assert!(f.remainder().encloses(reference("asin_one")?));
    assert_eq!(x.constant(D::ONE)?.acos()?.range()?, zero);
    Ok(())
}

#[test]
fn prove_containment_before_any_endpoint_shortcut() -> Result {
    let x = seed(D::ONE, 1, 24)?;
    let square = x.mul(&x)?;
    for sign in [-D::ONE, D::ONE] {
        for (shift, error) in [(1, RealError::Unresolved), (2, RealError::Domain)] {
            let y = square.add(&x.constant(D::from(shift))?)?;
            let signed = y.mul(&x.constant(sign.clone())?)?;
            assert_eq!(signed.asin().err(), Some(error));
            assert_eq!(signed.acos().err(), Some(error));
            assert_eq!(signed.asin_acos().err(), Some(error));
        }
    }
    Ok(())
}
