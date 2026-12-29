//! Exact root arithmetic against independent polynomials and rational identities.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::Equal;

use numkit::{
    AlgebraicReal as A, BigInt, BigUint, ConversionError, Rational as Q, RationalPolynomial as P,
};

type Test = Result<(), ConversionError>;

fn p<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(Q::from_integer))
}

fn root(poly: P, a: i128, b: i128) -> Result<A, ConversionError> {
    A::new(poly, Q::from_integer(a)..=Q::from_integer(b))
}

fn unique(value: Result<Option<A>, ConversionError>) -> Result<A, ConversionError> {
    value?.ok_or(ConversionError::Invalid)
}

#[test]
fn independent_square_roots() -> Test {
    let x = root(p([1, 0, -2]), 1, 2)?;
    let y = root(p([1, 0, -3]), 1, 2)?;
    // (√2 ± √3)² = 5 ± 2√6.
    let f = p([1, 0, -10, 0, 1]);
    let sum = unique(x.checked_add(&y, 0))?;
    assert_eq!(sum.polynomial(), &f);
    assert_eq!(sum, root(f.clone(), 3, 4)?);
    assert_eq!(x.checked_sub(&y, 0)?, None);
    let difference = unique(x.checked_sub(&y, 8))?;
    assert_eq!(difference, root(f, -1, 0)?);
    assert_eq!(unique(x.checked_mul(&y, 8))?, root(p([1, 0, -6]), 2, 3)?);
    assert_eq!(unique(x.checked_div(&y, 8))?, root(p([3, 0, -2]), 0, 1)?);
    // Both roots come from the same quartic. Their product is −1.
    let product = unique(sum.checked_mul(&difference, 32))?;
    assert_eq!(product, A::try_from(-Q::ONE)?);
    assert_eq!(x.bounds(), y.bounds());
    Ok(())
}

#[test]
fn odd_degree_resultants() -> Test {
    let x = root(p([-3, 0, 0, 6]), 1, 2)?;
    let y = root(
        P::new([Q::new(-2, 3)?, Q::ZERO, Q::ZERO, Q::from_integer(2)]),
        1,
        2,
    )?;
    // For x³ = 2 and y³ = 3, (z³ − (2 ± 3))³ = ±162z³.
    let sum = p([1, 0, 0, -15, 0, 0, -87, 0, 0, -125]);
    let difference = p([1, 0, 0, 3, 0, 0, 165, 0, 0, 1]);
    let a = unique(x.checked_add(&y, 12))?;
    let b = unique(x.checked_sub(&y, 12))?;
    assert_eq!(a.polynomial(), &sum);
    assert_eq!(b.polynomial(), &difference);
    assert_eq!(a, root(sum, 2, 3)?);
    assert_eq!(b, root(difference, -1, 0)?);
    let product = unique(x.checked_mul(&y, 8))?;
    assert_eq!(product, root(p([1, 0, 0, -6]), 1, 2)?);
    assert_eq!(product.multiplicity(), 3);
    assert_eq!(unique(x.checked_div(&y, 8))?, root(p([3, 0, 0, -2]), 0, 1)?);
    let z = root(p([1, 0, -3]), 1, 2)?;
    assert_eq!(
        unique(x.checked_mul(&z, 8))?,
        root(p([1, 0, 0, 0, 0, 0, -108]), 2, 3)?
    );
    Ok(())
}

#[test]
fn zero_specialization_and_extraneous_roots() -> Test {
    // Nonmonic polynomials each include a zero outside the isolator.
    // At t = 0 the second substituted polynomial is identically zero.
    let a = root(p([5, 0, -10, 0]), 1, 2)?;
    let b = root(p([-7, 0, 21, 0]), 1, 2)?;
    let product = unique(a.checked_mul(&b, 0))?;
    let expected = p([1, 0, -12, 0, 36, 0, 0, 0, 0, 0]);
    assert_eq!(product.polynomial(), &expected);
    assert_eq!(product.multiplicity(), 2);
    assert_eq!(product, root(p([1, 0, -6]), 2, 3)?);
    assert_eq!(product, unique(b.checked_mul(&a, 0))?);
    assert_eq!(unique(a.checked_div(&b, 8))?, root(p([3, 0, -2]), 0, 1)?);

    let q = p([1, 0, -2]);
    let x = root(&q * &q, 1, 2)?;
    let y = root(q, -2, -1)?;
    let z = unique(x.checked_add(&y, 8))?;
    assert_eq!(z.multiplicity(), 4);
    assert_eq!(z, A::try_from(Q::ZERO)?);
    assert_eq!(
        unique(x.checked_mul(&y, 8))?,
        A::try_from(Q::from_integer(-2))?
    );
    Ok(())
}

#[test]
fn poles_and_exact_operands() -> Test {
    let zero = root(p([1, 0, 1, 0]), -2, 3)?;
    let one = A::try_from(Q::ONE)?;
    let x = root(p([1, 0, -2]), -1, 2)?;
    let y = root(p([1, 0, -3]), -1, 2)?;
    assert_eq!(unique(x.checked_div(&y, 32))?, root(p([3, 0, -2]), 0, 1)?);
    assert_eq!(unique(x.checked_sub(&x, 0))?, zero);
    assert_eq!(unique(y.checked_div(&y, 0))?, one);
    assert_eq!(unique(zero.checked_div(&x, 0))?, zero);
    assert_eq!(unique(zero.checked_mul(&x, 0))?, zero);
    assert_eq!(unique(x.checked_add(&zero, 0))?, x);
    assert_eq!(
        unique(one.checked_sub(&x, 0))?,
        root(p([1, -2, -1]), -1, 0)?
    );
    for value in [&x, &zero] {
        assert_eq!(
            value.checked_div(&zero, 0),
            Err(ConversionError::DivisionByZero)
        );
    }

    let mut coeffs = vec![Q::ONE];
    coeffs.resize(A::MAX_DEGREE, Q::ZERO);
    coeffs.push(Q::from_integer(-2));
    let high = root(P::new(coeffs), 1, 2)?;
    let third = root(p([9, -6, 1]), 0, 1)?;
    // Recognizing the linear square-free factor avoids degree 64.
    let scaled = unique(high.checked_mul(&third, 0))?;
    assert_eq!(scaled.polynomial().degree(), Some(A::MAX_DEGREE));
    assert_eq!(scaled.checked_affine(&Q::from_integer(3), &Q::ZERO)?, high);
    assert_eq!(unique(high.checked_div(&high, 0))?, one);
    assert_eq!(unique(high.checked_sub(&high, 0))?, zero);
    Ok(())
}

#[test]
fn independent_rational_grid() -> Test {
    // Hidden roots k/3 and j/5 share their isolators with no other
    // real roots, but the conjugate products include ±2 and the
    // conjugate quotients include ±1/2.
    let mut count = 0;
    for k in -4..=4 {
        let x = root(p([3, -k]) * p([1, 0, 1]), -2, 2)?;
        for j in -5..=5 {
            let y = root(p([5, -j]) * p([1, 0, 4]), -2, 2)?;
            let a = unique(x.checked_add(&y, 64))?;
            let b = unique(x.checked_sub(&y, 64))?;
            let c = unique(x.checked_mul(&y, 64))?;
            for (value, num) in [(a, 5 * k + 3 * j), (b, 5 * k - 3 * j), (c, k * j)] {
                assert_eq!(value.try_cmp_rational(&Q::new(num, 15)?)?, Equal);
            }
            if j == 0 {
                assert_eq!(x.checked_div(&y, 64), Err(ConversionError::DivisionByZero));
            } else {
                let z = unique(x.checked_div(&y, 64))?;
                assert_eq!(z, root(p([3 * j, -5 * k]), -7, 7)?);
            }
            count += 1;
        }
    }
    assert_eq!(count, 99);
    Ok(())
}

#[test]
fn unresolved_image_does_not_change_inputs() -> Test {
    let lo = Q::new(-13, 10)?;
    let hi = Q::from_integer(2);
    let x = A::new(p([1, 0, -2]), lo.clone()..=hi.clone())?;
    let y = A::new(p([1, 0, -3]), lo.clone()..=hi.clone())?;
    for result in [
        x.checked_add(&y, 0),
        x.checked_sub(&y, 0),
        x.checked_mul(&y, 0),
        x.checked_div(&y, 0),
    ] {
        assert_eq!(result?, None);
    }
    for result in [
        x.checked_add(&y, 32),
        x.checked_sub(&y, 32),
        x.checked_mul(&y, 32),
        x.checked_div(&y, 32),
    ] {
        assert!(result?.is_some());
    }
    assert_eq!(x.bounds(), (&lo, &hi));
    assert_eq!(y.bounds(), (&lo, &hi));
    Ok(())
}

fn power(n: usize) -> Result<Q, ConversionError> {
    Q::from_ratio(BigInt::from(1u8) << n, BigUint::from(1u8))
}

#[test]
fn large_degrees_coefficients_and_images() -> Test {
    let x = root(p([1, 0, 0, 0, 0, 0, -2]), 1, 2)?;
    let y = root(p([1, 0, 0, 0, 0, 0, -3]), 1, 2)?;
    // Each general operation interpolates a degree-36 resultant.
    for (result, lo, hi) in [
        (x.checked_add(&y, 8), 2, 3),
        (x.checked_sub(&y, 8), -1, 0),
        (x.checked_mul(&y, 8), 1, 2),
        (x.checked_div(&y, 8), 0, 1),
    ] {
        let result = unique(result)?;
        assert_eq!(result.polynomial().degree(), Some(36));
        assert!(result.try_cmp_rational(&Q::from_integer(lo))?.is_gt());
        assert!(result.try_cmp_rational(&Q::from_integer(hi))?.is_lt());
    }
    assert_eq!(unique(x.checked_sub(&x, u32::MAX))?, A::try_from(Q::ZERO)?);
    assert_eq!(unique(x.checked_div(&x, u32::MAX))?, A::try_from(Q::ONE)?);

    // The fourth powers of the product's conjugates are 3·2^1000.
    // The resultant squares this quartic, giving a 2004-bit constant.
    let wide = A::new(
        P::new([Q::ONE, Q::ZERO, -power(500)?]),
        Q::ZERO..=power(251)?,
    )?;
    let fourth = root(p([1, 0, 0, 0, -3]), 1, 2)?;
    let product = unique(wide.checked_mul(&fourth, 8))?;
    let quartic = P::new([
        Q::ONE,
        Q::ZERO,
        Q::ZERO,
        Q::ZERO,
        -power(1000)? * Q::from_integer(3),
    ]);
    assert_eq!(product.polynomial(), &(&quartic * &quartic));
    assert_eq!(product, A::new(quartic, power(250)?..=power(251)?)?);
    assert_eq!(product.multiplicity(), 2);

    // Clear the input denominator. The product satisfies t⁶ = 9/2^1200.
    let tiny = root(P::new([power(400)?, Q::ZERO, -Q::ONE]), 0, 1)?;
    let cube = root(p([1, 0, 0, -3]), 1, 2)?;
    let product = unique(tiny.checked_mul(&cube, 8))?;
    let sixth = P::new([
        Q::ONE,
        Q::ZERO,
        Q::ZERO,
        Q::ZERO,
        Q::ZERO,
        Q::ZERO,
        -power(1200)?.checked_recip()? * Q::from_integer(9),
    ]);
    assert_eq!(product.polynomial(), &sixth);
    assert_eq!(product, root(sixth, 0, 1)?);
    let huge = A::new(
        P::new([Q::ONE, Q::ZERO, -power(300)?]),
        Q::ZERO..=power(151)?,
    )?;
    let other = root(p([1, 0, -3]), 1, 2)?;
    let square = P::new([Q::ONE, Q::ZERO, -power(300)? * Q::from_integer(3)]);
    let product = unique(huge.checked_mul(&other, 8))?;
    assert_eq!(product.polynomial(), &(&square * &square));
    assert_eq!(product, A::new(square, power(150)?..=power(151)?)?);

    let hi = power(4200)?;
    let span = A::new(p([1, 0, -2]), Q::ONE..=hi.clone())?;
    assert_eq!(
        unique(span.checked_mul(&other, 0))?,
        root(p([1, 0, -6]), 2, 3)?
    );
    // The sum lies above 2, excluding each other conjugate.
    assert_eq!(
        unique(span.checked_add(&other, 0))?,
        root(p([1, 0, -10, 0, 1]), 3, 4)?
    );
    // Subtraction with such a wide isolator still needs refinement.
    assert_eq!(span.checked_sub(&other, 0)?, None);
    assert_eq!(span.bounds(), (&Q::ONE, &hi));
    Ok(())
}
