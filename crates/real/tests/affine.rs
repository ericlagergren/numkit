//! Checks that shared measurements preserve dependence through arithmetic.
use numkit::{Ball, Decimal, Rational as Q};
use numkit_real::{Affine, Bounds, DecimalSet as RealSet, RealError, SetImage};
type Result = core::result::Result<(), RealError>;

fn measured(a: i32, b: i32) -> core::result::Result<RealSet, RealError> {
    Ok(RealSet::from(Bounds::new(
        Decimal::from(a),
        Decimal::from(b),
    )?))
}

#[test]
fn only_reused_symbols_cancel() -> Result {
    let sample = measured(-2, 3)?;
    let x = sample.affine()?;
    let same = x.clone();
    let other = sample.affine()?;
    let zero = x.sub(&same)?;
    assert_eq!(zero.symbols(), 0);
    assert_eq!(zero.exact_bounds(), Some((Q::ZERO, Q::ZERO)));
    assert_eq!(x.sub(&other)?.symbols(), 2);
    assert_eq!(
        x.sub(&other)?.exact_bounds(),
        Some((Q::from_integer(-5), Q::from_integer(5)))
    );
    assert_eq!(
        x.add(&other)?.sub(&same)?.exact_bounds(),
        other.exact_bounds()
    );
    let point = measured(2, 2)?.affine()?;
    assert_eq!(point.symbols(), 0);
    assert_eq!(point.mul(&x)?.exact_bounds(), x.add(&x)?.exact_bounds());
    Ok(())
}

#[test]
fn repeated_variable_and_mixed_products() -> Result {
    let unit = measured(0, 1)?;
    let ball = Ball::new(Decimal::new(5, 1), Decimal::new(5, 1))?;
    for source in [unit, RealSet::from(ball)] {
        let x = source.affine()?;
        let complement = Affine::<Decimal>::constant(Q::ONE)?.sub(&x)?;
        let p = x.mul(&complement)?;
        assert_eq!(p.exact_bounds(), Some((Q::ZERO, Q::new(1, 4)?)));
        assert_eq!(p.symbols(), 1);
        assert_eq!(p.sub(&p.clone())?.symbols(), 0);
        // A newly evaluated product has a fresh error term.
        assert_eq!(p.sub(&x.mul(&complement)?)?.symbols(), 2);
        assert_eq!(source.product_at(&source, 20)?, source.bounds_at(20)?);
    }
    let x = measured(-1, 1)?.affine()?;
    let y = measured(-1, 1)?.affine()?;
    assert_eq!(x.mul(&x)?.exact_bounds(), Some((Q::ZERO, Q::ONE)));
    assert_eq!(
        x.add(&y)?.mul(&x.sub(&y)?)?.exact_bounds(),
        Some((-Q::ONE, Q::ONE))
    );
    Ok(())
}

#[test]
fn grid_enclosed_after_correlation_and_rounding() -> Result {
    let x = measured(-3, 1)?.affine()?;
    let y = measured(1, 4)?.affine()?;
    let third = Affine::<Decimal>::constant(Q::new(1, 3)?)?;
    let form = x.mul(&y)?.sub(&x)?.mul(&x.add(&y.mul(&third)?)?)?;
    let (lo, hi) = form.exact_bounds().ok_or(RealError::Unresolved)?;
    for i in -12..=4 {
        for j in 4..=16 {
            let a = Q::new(i, 4)?;
            let b = Q::new(j, 4)?;
            let actual = (&a * &b - &a) * (&a + &b / Q::from_integer(3));
            assert!(lo <= actual && actual <= hi);
        }
    }
    for digits in [1, 4, 29] {
        let SetImage::Defined(bounds) = form.bounds_at(digits)? else {
            return Err(RealError::Unresolved);
        };
        let (a, b) = bounds.into_bounds();
        assert!(a.to_rational()? <= lo && hi <= b.to_rational()?);
    }
    assert_eq!(
        third.bounds_at(2)?,
        SetImage::Defined(Bounds::new(Decimal::new(33, 2), Decimal::new(34, 2))?)
    );
    Ok(())
}

#[test]
fn empty_sets_and_precision_errors() -> Result {
    let e = RealSet::Empty.affine()?;
    let x = measured(0, 1)?.affine()?;
    for empty in [e.add(&x)?, x.sub(&e)?, e.mul(&x)?, e.sub(&e)?] {
        assert_eq!(empty.symbols(), 0);
        assert_eq!(empty.exact_bounds(), None);
        assert_eq!(empty.bounds_at(8)?, SetImage::Empty);
        assert_eq!(empty.bounds_at(0), Err(RealError::Limit));
    }
    assert_eq!(x.bounds_at(0), Err(RealError::Limit));
    Ok(())
}

#[test]
fn limits_apply_after_cancellation() -> Result {
    let source = measured(0, 1)?;
    let mut sum = Affine::<Decimal>::constant(Q::ZERO)?;
    for _ in 0..Affine::<Decimal>::MAX_SYMBOLS {
        sum = sum.add(&source.affine()?)?;
    }
    assert_eq!(sum.symbols(), Affine::<Decimal>::MAX_SYMBOLS);
    assert!(matches!(sum.add(&source.affine()?), Err(RealError::Limit)));
    assert_eq!(sum.sub(&sum)?.symbols(), 0);
    let two = Q::from_integer(2);
    let wide = Affine::<Decimal>::constant(two.checked_powi(4095)?)?;
    assert!(matches!(wide.add(&wide), Err(RealError::Limit)));
    assert!(matches!(
        Affine::<Decimal>::constant(two.checked_powi(-4096)?),
        Err(RealError::Limit)
    ));
    let tiny = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::new(1, 4097))?);
    assert!(matches!(tiny.affine(), Err(RealError::Limit)));
    Ok(())
}
