//! Degree-four field arithmetic and exact root isolation.
#![cfg(feature = "alloc")]

use core::cmp::Ordering;

use numkit::{
    AlgebraicReal, Biquadratic as B, Context, ConversionError, QuadraticSurd, Rational as Q,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn value(terms: [i128; 4]) -> Result<B, ConversionError> {
    B::new([2, 3].map(Q::from_integer), terms.map(Q::from_integer))
}

fn vanishes(x: &B) -> Test {
    let mut sum = value([0; 4])?;
    if sum.basis() != x.basis() {
        sum = x.checked_sub(x)?;
    }
    for q in x.minimal_polynomial()? {
        let a = B::new(x.basis().clone(), [q, Q::ZERO, Q::ZERO, Q::ZERO])?;
        sum = sum.checked_mul(x)?.checked_add(&a)?;
    }
    assert_eq!(sum, value([0; 4])?);
    Ok(())
}

#[test]
fn sum_of_independent_roots() -> Test {
    let r = Q::from_integer;
    let a = QuadraticSurd::sqrt(r(2))?;
    let b = QuadraticSurd::sqrt(r(3))?;
    assert_eq!(a.checked_add(&b), Err(ConversionError::Inexact));
    let x = B::sum_surds(&a, &b)?;
    assert_eq!(x, value([0, 1, 1, 0])?);
    assert_eq!(x.minimal_polynomial()?, [1, 0, -10, 0, 1].map(r));
    assert_eq!(x.checked_mul(&x)?, value([5, 0, 0, 2])?);
    assert_eq!(x.checked_recip()?, value([0, -1, 1, 0])?);
    assert!(x.isolates(&r(3), &r(4))?);
    assert!(!x.isolates(&r(0), &r(4))?);
    assert!(!x.isolates(&r(0), &r(1))?);
    let (lo, hi) = x.enclose(&mut Context::DECIMAL64.clone())?.into_bounds();
    assert!(x.isolates(&lo.to_rational()?, &hi.to_rational()?)?);
    vanishes(&x)
}

#[test]
fn dependent_generators_and_lower_degrees() -> Test {
    let r = Q::from_integer;
    for pair in [[2, 8], [9, 2], [0, 1], [-1, 2], [15, 15]] {
        assert_eq!(
            B::new(pair.map(r), [0; 4].map(r)),
            Err(ConversionError::Invalid)
        );
    }
    for x in [
        value([2, 1, 0, 0])?,
        value([2, 0, -1, 0])?,
        value([2, 0, 0, -1])?,
    ] {
        assert_eq!(x.minimal_polynomial()?.len(), 3);
        assert!(!x.isolates(&r(-4), &r(5))?);
        vanishes(&x)?;
    }
    // Coefficients begin with the leading one, also for shifted radicals.
    assert_eq!(
        value([2, 1, 0, 0])?.minimal_polynomial()?,
        [1, -4, 2].map(r)
    );
    assert_eq!(
        value([2, 1, 1, 0])?.minimal_polynomial()?,
        [1, -8, 14, 8, -23].map(r)
    );
    let y = value([2, 0, 0, 0])?;
    assert_eq!(y.minimal_polynomial()?, [r(1), r(-2)]);
    assert!(y.isolates(&r(1), &r(3))?);
    assert!(!y.isolates(&r(2), &r(3))?);
    assert_eq!(y.isolates(&r(3), &r(3)), Err(ConversionError::Invalid));
    assert_eq!(
        y.checked_div(&value([0; 4])?),
        Err(ConversionError::DivisionByZero)
    );
    vanishes(&y)
}

#[test]
fn change_of_generators_and_foreign_fields() -> Test {
    let r = Q::from_integer;
    let x = value([1, 4, 3, 2])?;
    let y = B::new([Q::new(3, 4)?, r(8)], [1, 6, 2, 2].map(r))?;
    assert_eq!(x, y);
    assert_eq!(x.checked_cmp(&y)?, Ordering::Equal);
    assert_eq!(x.checked_div(&y)?, value([1, 0, 0, 0])?);
    let z = B::new([6, 2].map(r), [1, 2, 4, 0].map(r))?;
    assert_eq!(x.checked_sub(&z)?, value([0, 0, 3, 0])?);
    let foreign = B::new([5, 2].map(r), [0, 1, 0, 0].map(r))?;
    assert_ne!(foreign, x);
    assert_eq!(x.checked_mul(&foreign), Err(ConversionError::Inexact));
    assert_eq!(x.checked_cmp(&foreign), Err(ConversionError::Inexact));
    Ok(())
}

#[test]
fn wide_coefficients_and_near_cancellation() -> Test {
    let two = Q::from_integer(2);
    let huge = two.checked_powi(4095)?;
    let r = Q::from_integer;
    let x = B::new([2, 3].map(r), [huge.clone(), Q::ONE, Q::ZERO, Q::ZERO])?;
    let twice = x.checked_add(&x)?;
    assert_eq!(
        twice.coefficients(),
        &[&huge + &huge, r(2), Q::ZERO, Q::ZERO]
    );
    assert_eq!(twice.checked_sub(&x)?, x);
    assert_eq!(
        x.minimal_polynomial()?,
        [Q::ONE, -&huge * &two, &huge * &huge - &two]
    );
    assert_eq!(x.checked_mul(&x.checked_recip()?)?, value([1, 0, 0, 0])?);
    vanishes(&x)?;
    assert_eq!(x.checked_div(&x)?, value([1, 0, 0, 0])?);
    let mut y = value([0, -1, 1, 0])?;
    let zero = value([0; 4])?;
    for _ in 0..12 {
        y = y.checked_mul(&y)?;
        assert_eq!(y.checked_cmp(&zero)?, Ordering::Greater);
        assert_eq!(zero.checked_cmp(&y)?, Ordering::Less);
    }
    Ok(())
}

#[test]
fn rescaled_generators_and_cancelled_translations() -> Test {
    let r = Q::from_integer;
    let huge = r(2).checked_powi(4100)?;
    let tiny = huge.checked_recip()?;
    let d = &huge * &huge * r(2);
    let e = &tiny * &tiny * r(3);
    let scaled = B::new([d.clone(), e], [Q::ZERO, tiny, huge.clone(), Q::ZERO])?;
    let sum = value([0, 1, 1, 0])?;
    assert_eq!(scaled, sum);
    assert_eq!(scaled.checked_sub(&sum)?, value([0; 4])?);
    assert_eq!(scaled.minimal_polynomial()?, [1, 0, -10, 0, 1].map(r));
    assert_eq!(
        B::new([d, r(2)], [0; 4].map(r)),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        B::new([&huge * &huge, r(3)], [0; 4].map(r)),
        Err(ConversionError::Invalid)
    );
    let x = QuadraticSurd::new(huge.clone(), Q::ONE, r(2))?;
    let y = QuadraticSurd::new(-huge, Q::ONE, r(3))?;
    assert_eq!(B::sum_surds(&x, &y)?, sum);
    Ok(())
}

#[test]
fn translated_and_tiny_conjugates() -> Test {
    let r = Q::from_integer;
    let huge = r(2).checked_powi(4100)?;
    let tiny = huge.checked_recip()?;
    let shifted = B::new([2, 3].map(r), [huge.clone(), Q::ONE, Q::ONE, Q::ZERO])?;
    let lo = &huge + r(3);
    let hi = &huge + r(4);
    assert!(shifted.isolates(&lo, &hi)?);
    assert!(!shifted.isolates(&huge, &hi)?);
    let exact = AlgebraicReal::try_from(&shifted)?;
    assert_eq!(exact.try_cmp_rational(&lo)?, Ordering::Greater);
    assert_eq!(exact.try_cmp_rational(&hi)?, Ordering::Less);
    vanishes(&shifted)?;

    // Four signed combinations of √2 and √3, scaled far below one.
    for (b, c, left, right) in [
        (1, 1, 3, 4),
        (-1, 1, 0, 1),
        (1, -1, -1, 0),
        (-1, -1, -4, -3),
    ] {
        let x = B::new(
            [2, 3].map(r),
            [Q::ZERO, r(b) * &tiny, r(c) * &tiny, Q::ZERO],
        )?;
        let (lo, hi) = (r(left) * &tiny, r(right) * &tiny);
        assert!(x.isolates(&lo, &hi)?);
        let selected = AlgebraicReal::try_from(&x)?;
        assert_eq!(selected.try_cmp_rational(&lo)?, Ordering::Greater);
        assert_eq!(selected.try_cmp_rational(&hi)?, Ordering::Less);
        let (a, b) = selected.bounds();
        assert!(x.isolates(a, b)?);
    }
    Ok(())
}

#[test]
fn flint_qqbar_witnesses() -> Test {
    let scale = Q::from_integer(10).checked_powi(48)?;
    for row in include_str!("biquadratic.txt").lines() {
        let mut items = row.split_ascii_whitespace();
        let mut get = || items.next().ok_or("missing field");
        let basis = [get()?.parse()?, get()?.parse()?];
        let mut read = || -> Result<B, Box<dyn std::error::Error>> {
            Ok(B::new(
                basis.clone(),
                [
                    get()?.parse()?,
                    get()?.parse()?,
                    get()?.parse()?,
                    get()?.parse()?,
                ],
            )?)
        };
        let a = read()?;
        let b = read()?;
        let order: i8 = get()?.parse()?;
        assert_eq!(a.checked_cmp(&b)?, order.cmp(&0));
        assert_eq!(a == b, order == 0);
        for z in [
            a.checked_add(&b)?,
            a.checked_sub(&b)?,
            a.checked_mul(&b)?,
            a.checked_div(&b)?,
        ] {
            let bound: Q = get()?.parse()?;
            let lo = bound.checked_div(&scale)?;
            let hi = (&bound + Q::ONE).checked_div(&scale)?;
            assert!(z.isolates(&lo, &hi)?);
            let root = AlgebraicReal::try_from(&z)?;
            assert_eq!(root.try_cmp_rational(&lo)?, Ordering::Greater);
            assert_eq!(root.try_cmp_rational(&hi)?, Ordering::Less);
            vanishes(&z)?;
        }
        assert!(items.next().is_none());
    }
    Ok(())
}
