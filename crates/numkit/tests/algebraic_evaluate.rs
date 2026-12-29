//! Polynomial images via a single defining polynomial.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::Equal;

use numkit::{AlgebraicReal as A, ConversionError, Rational as Q, RationalPolynomial as P};

type Test = Result<(), ConversionError>;

fn q(x: i128) -> Q {
    Q::from_integer(x)
}

fn p<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(q))
}

fn root(poly: P, a: i128, b: i128) -> Result<A, ConversionError> {
    A::new(poly, q(a)..=q(b))
}

fn unique(value: Result<Option<A>, ConversionError>) -> Result<A, ConversionError> {
    value?.ok_or(ConversionError::Invalid)
}

#[test]
fn preserves_a_single_input_degree() -> Test {
    let x = root(p([1, 0, 0, 0, 0, 0, -2]), 1, 2)?;
    let shifted = x.checked_affine(&Q::ONE, &Q::ONE)?;
    // Horner with a general product would first form x(x+1).
    // Two independent degree-six operands would require degree 36.
    let product = unique(x.checked_mul(&shifted, 32))?;
    assert_eq!(product.polynomial().degree(), Some(36));
    let f = p([1, 1, 1]);
    let y = unique(f.evaluate_algebraic(&x, 0))?;
    let expected = p([1, -6, 15, -24, 9, 6, 1]);
    assert_eq!(y.polynomial(), &expected);
    assert_eq!(y, root(expected, 3, 4)?);
    assert_eq!(y, product.checked_affine(&Q::ONE, &Q::ONE)?);
    Ok(())
}

#[test]
fn nonmonic_and_fractional_coefficients() -> Test {
    // For x³=2 and y=x²−x, y³=6(x−x²)+2.
    let x = root(p([-3, 0, 0, 6]), -3, 2)?;
    let y = unique(p([1, -1, 0]).evaluate_algebraic(&x, 0))?;
    assert_eq!(y.polynomial(), &p([1, 0, 6, -2]));
    assert_eq!(y, root(p([1, 0, 6, -2]), 0, 1)?);

    // y = 2 ± √2/3 satisfies 9(y−2)²=2.
    let f = P::new([Q::ONE, Q::new(1, 3)?, Q::ZERO]);
    let input = P::new([Q::new(-1, 7)?, Q::ZERO, Q::new(2, 7)?]);
    for (a, b, c) in [(-2, 1, 1), (-1, 2, 2)] {
        let value = root(input.clone(), a, b)?;
        let out = unique(f.evaluate_algebraic(&value, 16))?;
        assert_eq!(out, root(p([9, -36, 34]), c, c + 1)?);
    }
    Ok(())
}

#[test]
fn repeated_values_and_extraneous_roots() -> Test {
    let f = p([1, 0, -2]);
    let x = root(&f * &f, 1, 2)?;
    let vanished = unique(f.evaluate_algebraic(&x, 0))?;
    assert_eq!(vanished, A::try_from(Q::ZERO)?);
    assert_eq!(vanished.multiplicity(), 4);
    assert_eq!(vanished.polynomial(), &p([1, 0, 0, 0, 0]));

    // The extra root at zero maps to −2, outside the selected image.
    let with_zero = root(&f * p([1, 0]), 1, 2)?;
    let y = unique(f.evaluate_algebraic(&with_zero, 0))?;
    assert_eq!(y.polynomial(), &p([1, 2, 0, 0]));
    assert_eq!(y.multiplicity(), 2);
    assert_eq!(y, vanished);

    // Nonreal roots can map to real values. Both ±i map to −1.
    let cubic = root(p([1, -2, 1, -2]), -4, 4)?;
    let square = p([1, 0, 0]);
    assert_eq!(square.evaluate_algebraic(&cubic, 0)?, None);
    let image = unique(square.evaluate_algebraic(&cubic, 1))?;
    assert_eq!(image.polynomial(), &p([1, -2, -7, -4]));
    assert_eq!(image, A::try_from(q(4))?);
    Ok(())
}

#[test]
fn separate_both_an_ascending_and_descending_branch() -> Test {
    let f = p([1, 1, 0]);
    for (a, b, c, steps) in [(-1, 2, 3, 1), (-3, 1, 0, 2)] {
        let x = root(p([1, 0, -2]), a, b)?;
        let before = x.clone();
        assert_eq!(f.evaluate_algebraic(&x, steps - 1)?, None);
        let y = unique(f.evaluate_algebraic(&x, steps))?;
        // x²+x = 2 ± √2.
        assert_eq!(y, root(p([1, -4, 2]), c, c + 1)?);
        assert_eq!(x.bounds(), before.bounds());
    }
    Ok(())
}

#[test]
fn constants_affine_and_recognized_points() -> Test {
    let x = root(p([1, 0, -2]), 1, 2)?;
    assert_eq!(
        unique(P::ZERO.evaluate_algebraic(&x, 0))?,
        A::try_from(Q::ZERO)?
    );
    assert_eq!(
        unique(p([7]).evaluate_algebraic(&x, 0))?,
        A::try_from(q(7))?
    );
    let linear = p([-2, 3]);
    assert_eq!(
        unique(linear.evaluate_algebraic(&x, 0))?,
        x.checked_affine(&q(-2), &q(3))?
    );
    let third = root(p([9, -6, 1]), 0, 1)?;
    let f = p([3, 0, -1, 1]);
    let y = unique(f.evaluate_algebraic(&third, 0))?;
    let expected = Q::new(7, 9)?;
    assert_eq!(y.bounds(), (&expected, &expected));

    // Each rational lies in a cubic with nonreal conjugates.
    for i in -5..=5 {
        let value = root(p([3, -i, 3, -i]), -2, 2)?;
        let exact = Q::new(i, 3)?;
        for poly in [p([2, -3, 1]), p([-2, 7, 0, 5]), p([1, 0, -2, 1, -3])] {
            let out = unique(poly.evaluate_algebraic(&value, 64))?;
            assert_eq!(out.try_cmp_rational(&poly.evaluate(&exact))?, Equal);
        }
    }
    Ok(())
}

fn monomial(n: usize) -> P {
    let mut c = vec![Q::ONE];
    c.resize(n + 1, Q::ZERO);
    P::new(c)
}

#[test]
fn large_maps_at_zero() -> Test {
    let x = A::try_from(Q::ZERO)?;
    assert_eq!(unique(P::ZERO.evaluate_algebraic(&x, u32::MAX))?, x);
    assert_eq!(unique(monomial(33).evaluate_algebraic(&x, 0))?, x);
    let huge = q(2).checked_powi(512)?;
    assert_eq!(
        unique(P::new([huge, q(1)]).evaluate_algebraic(&x, 0))?,
        A::try_from(Q::ONE)?
    );
    let denominators = P::new([
        q(2).checked_powi(-400)?,
        q(3).checked_powi(-250)?,
        q(5).checked_powi(-170)?,
    ]);
    assert_eq!(
        unique(denominators.evaluate_algebraic(&x, 0))?,
        A::try_from(q(5).checked_powi(-170)?)?
    );
    assert_eq!(
        unique(monomial(32).evaluate_algebraic(&x, A::MAX_STEPS))?,
        x
    );
    let z = root(p([1, 0, -2]), 1, 2)?;
    assert_eq!(
        monomial(32).evaluate_algebraic(&z, 8)?,
        z.checked_powi(32, 8)?
    );
    assert_eq!(
        unique(monomial(33).evaluate_algebraic(&z, 8))?,
        z.checked_affine(&q(65536), &Q::ZERO)?
    );
    Ok(())
}

#[test]
fn large_horner_images_and_resultants() -> Test {
    let f = p([1, 0, -2]);
    let upper = q(2).checked_powi(2048)?;
    let x = A::new(f.clone(), Q::ONE..=upper.clone())?;
    assert_eq!(unique(f.evaluate_algebraic(&x, 0))?, A::try_from(Q::ZERO)?);
    assert_eq!(x.bounds(), (&Q::ONE, &upper));

    // The intermediate product reaches 2^4096 before subtraction.
    let affine = A::new(f.clone(), Q::ONE..=q(2).checked_powi(4095)?)?;
    assert_eq!(
        unique(p([2, -1]).evaluate_algebraic(&affine, 0))?,
        root(p([1, 2, -7]), 1, 2)?
    );

    let max = q(2).checked_powi(4096)? - Q::ONE;
    let y = A::new(f, Q::ONE..=max)?;
    assert_eq!(
        unique(p([1, 1, 0]).evaluate_algebraic(&y, 0))?,
        root(p([1, -4, 2]), 3, 4)?
    );
    // A rational result with a 4501-bit denominator.
    let point = A::try_from(q(2).checked_powi(-500)?)?;
    assert_eq!(
        unique(monomial(9).evaluate_algebraic(&point, 1))?,
        A::try_from(q(2).checked_powi(-4500)?)?
    );

    // The two conjugates map to the same root of (t−2³⁰⁰)².
    let wide = A::new(
        P::new([Q::ONE, Q::ZERO, -q(2).checked_powi(300)?]),
        Q::ZERO..=q(2).checked_powi(151)?,
    )?;
    let value = unique(monomial(2).evaluate_algebraic(&wide, 0))?;
    assert_eq!(value, A::try_from(q(2).checked_powi(300)?)?);
    assert_eq!(value.multiplicity(), 2);
    Ok(())
}
