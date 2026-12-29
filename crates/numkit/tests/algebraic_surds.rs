//! Exact radical conversions, root selection and limited quadratic recognition.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::{Greater, Less};

use numkit::{
    AlgebraicReal as A, Biquadratic as B, ConversionError, QuadraticSurd as S, Rational as Q,
    RationalPolynomial as P,
};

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

#[test]
fn quadratic_conjugates_and_square_factors() -> Test {
    let x = S::new(Q::new(5, 7)?, Q::new(-3, 4)?, q(8))?;
    let polynomial = p([-98, 140, 391]);
    for (value, a, b) in [(x.clone(), -2, 0), (x.conjugate(), 2, 3)] {
        let expected = root(polynomial.clone(), a, b)?;
        let isolated = A::try_from(&value)?;
        assert_eq!(isolated, expected);
        assert_eq!(isolated, A::try_from(value.clone())?);
        assert_eq!(expected.to_quadratic_surd()?, Some(value.clone()));
        assert_eq!(isolated.to_quadratic_surd()?, Some(value));
    }
    let rational = S::new(Q::new(1, 3)?, Q::new(-2, 3)?, Q::new(81, 16)?)?;
    let point = A::try_from(&rational)?;
    let exact = Q::new(-7, 6)?;
    assert_eq!(point.bounds(), (&exact, &exact));
    assert_eq!(point.to_quadratic_surd()?, Some(rational));
    Ok(())
}

#[test]
fn add_independent_radicals_and_cancel_dependent_ones() -> Test {
    let x = S::new(q(0), Q::new(1, 2)?, q(8))?;
    let y = S::new(q(0), Q::new(1, 2)?, q(12))?;
    let z = S::new(q(0), Q::new(-1, 5)?, q(50))?;
    assert_eq!(x.checked_add(&y), Err(ConversionError::Inexact));
    let a = A::try_from(&x)?;
    let b = A::try_from(&y)?;
    let pair = B::sum_surds(&x, &y)?;
    let sum = A::try_from(pair.clone())?;
    assert_eq!(sum, A::try_from(&pair)?);
    assert_eq!(a.checked_add(&b, 16)?, Some(sum.clone()));
    assert_eq!(sum, root(p([1, 0, -10, 0, 1]), 3, 4)?);
    assert_eq!(sum.to_quadratic_surd()?, None);

    assert_eq!(B::sum_surds(&x, &z), Err(ConversionError::Invalid));
    assert_eq!(
        a.checked_add(&A::try_from(&z)?, 16)?,
        Some(A::try_from(q(0))?)
    );
    assert_eq!(A::try_from(x.checked_add(&z)?)?, A::try_from(q(0))?);
    let dependent = S::sqrt(q(18))?;
    assert_eq!(
        a.checked_add(&A::try_from(&dependent)?, 16)?,
        Some(A::try_from(x.checked_add(&dependent)?)?)
    );
    Ok(())
}

#[test]
fn add_a_third_independent_radical() -> Test {
    let pair = B::new([q(2), q(3)], [q(0), q(1), q(1), q(0)])?;
    let third = S::sqrt(q(5))?;
    let sum = A::try_from(&pair)?.checked_add(&A::try_from(third)?, 32)?;
    // Multiply the quartic for √2 + √3 at t − √5 and t + √5.
    let polynomial = p([1, 0, -40, 0, 352, 0, -960, 0, 576]);
    assert_eq!(sum, Some(root(polynomial, 5, 6)?));
    Ok(())
}

#[test]
fn all_four_conjugates_and_alternative_bases() -> Test {
    // For z = 1 + 2√2 − 3√3 + √6, eliminating the radicals yields
    // (z² − 2z − 24)² = 8(2z − 11)². Both generator signs vary.
    let polynomial = p([1, -4, -76, 448, -392]);
    for (i, j, lo) in [(-1, -1, 5), (-1, 1, -10), (1, -1, 6), (1, 1, 1)] {
        let x = B::new([q(2), q(3)], [1, 2 * i, -3 * j, i * j].map(q))?;
        let y = B::new([q(3), q(8)], [q(1), q(-3 * j), q(i), Q::new(i * j, 2)?])?;
        let actual = A::try_from(&x)?;
        assert_eq!(actual.polynomial(), &polynomial);
        assert_eq!(actual, root(polynomial.clone(), lo, lo + 1)?);
        assert_eq!(actual, A::try_from(&y)?);
        assert!(x.isolates(actual.bounds().0, actual.bounds().1)?);
    }
    Ok(())
}

#[test]
fn proper_subfields_and_zero_endpoints() -> Test {
    for a in [Q::ZERO, Q::new(-2, 3)?] {
        let rational = B::new([q(2), q(3)], [a.clone(), q(0), q(0), q(0)])?;
        let point = A::try_from(&rational)?;
        assert_eq!(point.bounds(), (&a, &a));
        assert_eq!(point.to_quadratic_surd()?, Some(S::from(a)));
    }
    for (b, c, f, d) in [(1, 0, 0, 2), (0, 1, 0, 3), (0, 0, 1, 6)] {
        for sign in [-1, 1] {
            let x = B::new([q(2), q(3)], [0, sign * b, sign * c, sign * f].map(q))?;
            let isolated = A::try_from(x)?;
            let exact = S::new(q(0), q(sign), q(d))?;
            assert_eq!(isolated, A::try_from(&exact)?);
            assert_eq!(isolated.to_quadratic_surd()?, Some(exact));
            let (lo, hi) = isolated.bounds();
            let zero_endpoint = if sign < 0 { hi } else { lo };
            assert_eq!(zero_endpoint, &Q::ZERO);
        }
    }
    Ok(())
}

#[test]
fn closely_spaced_positive_roots() -> Test {
    // The two conjugates flanking √2 differ by 2⁻¹⁰⁹·√3.
    let center = A::try_from(S::sqrt(q(2))?)?;
    let tiny = q(2).checked_powi(-110)?;
    let mut previous = None;
    for (c, order) in [(-&tiny, Less), (tiny, Greater)] {
        let x = B::new([q(2), q(3)], [q(0), q(1), c, q(0)])?;
        let y = A::try_from(&x)?;
        let (lower, upper) = y.bounds();
        assert!(x.isolates(lower, upper)?);
        assert!(upper - lower < q(2).checked_powi(-100)?);
        assert_eq!(y.try_cmp(&center, 256)?, Some(order));
        if let Some(lo) = previous {
            assert_eq!(y.try_cmp(&lo, 1)?, Some(Greater));
        }
        previous = Some(y);
    }
    Ok(())
}

#[test]
fn repeated_and_unrecognized_factors() -> Test {
    let radical = p([1, 0, -2]);
    let extra = p([1, -5]);
    let repeated = &radical * &radical * &extra;
    let expected = S::sqrt(q(2))?;
    let y = root(repeated, 0, 2)?;
    assert_eq!(y.multiplicity(), 2);
    assert_eq!(y.to_quadratic_surd()?, Some(expected.clone()));
    let hidden = root(radical * extra, 0, 2)?;
    assert_eq!(hidden, A::try_from(expected)?);
    assert_eq!(hidden.to_quadratic_surd()?, None);

    let mut rational = root(p([1, -1, 1, -1]), 0, 2)?;
    assert_eq!(rational.to_quadratic_surd()?, None);
    rational.refine(1)?;
    assert_eq!(rational.to_quadratic_surd()?, Some(S::from(q(1))));
    let zero = root(p([1, 0, 1, 0]), -1, 2)?;
    assert_eq!(zero.to_quadratic_surd()?, Some(S::from(q(0))));
    Ok(())
}

#[test]
fn compare_to_vertex_before_choosing_the_sign() -> Test {
    // Both intervals straddle the vertex 2 of a nonmonic quadratic.
    for (a, b, sign) in [(0, 3, -1), (1, 4, 1)] {
        let x = root(p([-5, 20, -5]), a, b)?;
        assert_eq!(x.to_quadratic_surd()?, Some(S::new(q(2), q(sign), q(3))?));
    }
    // Distinct rational roots can also share a quadratic factor.
    for (a, b, expected) in [(0, 1, Q::new(1, 2)?), (1, 2, Q::new(3, 2)?)] {
        let x = root(p([4, -8, 3]), a, b)?;
        assert_eq!(x.to_quadratic_surd()?, Some(S::from(expected)));
    }
    Ok(())
}

#[test]
fn large_rational_and_radical_conversions() -> Test {
    let large = q(2).checked_powi(511)?;
    let huge = q(2).checked_powi(4097)?;
    let shifted = S::new(large.clone(), q(1), q(2))?;
    for surd in [S::sqrt(huge.clone())?, S::from(huge), shifted.clone()] {
        assert_eq!(A::try_from(&surd)?.to_quadratic_surd()?, Some(surd));
    }
    let quadratic = B::new([q(2), q(3)], [large, q(1), q(0), q(0)])?;
    assert_eq!(A::try_from(quadratic)?, A::try_from(shifted)?);
    let tiny = q(2).checked_powi(-130)?;
    let quartic = B::new([q(2), q(3)], [q(0), q(1), tiny.clone(), q(0)])?;
    let sum = A::try_from(quartic)?;
    let a = A::try_from(S::sqrt(q(2))?)?;
    let b = A::try_from(S::new(q(0), tiny, q(3))?)?;
    assert_eq!(a.checked_add(&b, 300)?, Some(sum));

    // The minimal polynomial has a constant term wider than 4096 bits.
    let shift = q(2).checked_powi(2049)?;
    let wide = B::new([q(2), q(3)], [shift.clone(), q(1), q(0), q(0)])?;
    let expected = S::new(shift, q(1), q(2))?;
    assert_eq!(A::try_from(wide)?.to_quadratic_surd()?, Some(expected));
    Ok(())
}
