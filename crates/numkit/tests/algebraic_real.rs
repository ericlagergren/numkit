//! Algebraic root identity, bounded separation and exact changes of variable.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    AlgebraicReal as A, BigInt, BigUint, ConversionError, Rational as Q, RationalPolynomial as P,
};

type Test = Result<(), ConversionError>;

fn p<const N: usize>(values: [i128; N]) -> P {
    P::new(values.map(Q::from_integer))
}

fn root(polynomial: P, a: i128, b: i128) -> Result<A, ConversionError> {
    A::new(polynomial, Q::from_integer(a)..=Q::from_integer(b))
}

#[test]
fn verify_closed_isolator() -> Test {
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(root(P::ZERO, 0, 1), invalid);
    assert_eq!(root(p([4]), 0, 1), invalid);
    assert_eq!(root(p([1, 0, 1]), -2, 2), invalid);
    assert_eq!(root(p([1, 0, -1]), -1, 1), invalid);
    assert_eq!(root(p([1, 0, -1]), -1, 3), invalid);
    assert_eq!(root(p([1, -1]), 2, 0), invalid);
    assert_eq!(root(p([1, -1]), 2, 2), invalid);
    for (a, b) in [(1, 1), (1, 2), (0, 1)] {
        let x = root(p([1, -2, 1]), a, b)?;
        assert_eq!(x.bounds(), (&Q::ONE, &Q::ONE));
        assert_eq!(x.multiplicity(), 2);
        assert_eq!(x.polynomial(), &p([1, -2, 1]));
        assert_eq!(x, A::try_from(Q::ONE)?);
    }
    Ok(())
}

#[test]
fn square_free_sign_survives_even_multiplicity() -> Test {
    let q = p([1, 0, -2]);
    let r = p([1, -5]);
    let poly = &q * &q * &r * &r * &r;
    let mut x = root(poly.clone(), 1, 2)?;
    let y = root(poly.clone(), -2, -1)?;
    assert_eq!(x.multiplicity(), 2);
    assert_eq!(y.multiplicity(), 2);
    assert_eq!(root(poly, 4, 6)?.multiplicity(), 3);
    for k in -48i128..=48 {
        let t = Q::new(k, 16)?;
        let sign = (2 * 16 * 16).cmp(&(k * k));
        assert_eq!(x.try_cmp_rational(&t)?, if k < 0 { Greater } else { sign });
        assert_eq!(
            y.try_cmp_rational(&t)?,
            if k > 0 { Less } else { sign.reverse() }
        );
    }
    x.refine(8)?;
    assert_eq!(x.bounds(), (&Q::new(362, 256)?, &Q::new(363, 256)?));
    assert_eq!(x.multiplicity(), 2);
    let simple = root(q, 0, 3)?;
    assert_eq!(x, simple);
    assert_eq!(simple.try_cmp(&x, 0)?, Some(Equal));
    assert_ne!(x, y);
    Ok(())
}

#[test]
fn rational_hit_and_touching_intervals() -> Test {
    let mut point = root(p([2, -3]), 1, 2)?;
    let hit = Q::new(3, 2)?;
    assert_eq!(point.try_cmp_rational(&hit)?, Equal);
    point.refine(10)?;
    assert_eq!(point.bounds(), (&hit, &hit));
    let wider = root(p([-2, 3]), -2, 4)?;
    assert_eq!(point.try_cmp(&wider, 0)?, Some(Equal));
    let low = root(p([1, 0, -2]), -2, 0)?;
    let high = root(p([1, 0, -2]), 0, 2)?;
    assert_eq!(low.try_cmp(&high, 0)?, Some(Less));
    assert_eq!(high.try_cmp(&low, 0)?, Some(Greater));
    let nested = A::new(p([1, 0, -2]), Q::ONE..=hit)?;
    assert_eq!(nested.try_cmp(&point, 0)?, Some(Less));
    assert_eq!(nested.try_cmp(&wider, 0)?, Some(Less));
    assert_eq!(high.try_cmp(&nested, 0)?, Some(Equal));
    Ok(())
}

#[test]
fn gcd_roots_outside_the_overlap_do_not_prove_equality() -> Test {
    let common = p([1, -5]);
    let a = root(p([1, 0, -2]) * &common, 1, 2)?;
    let b = root(p([1, 0, -3]) * &common, 1, 2)?;
    assert_ne!(a, b);
    assert_eq!(a.try_cmp(&b, 0)?, None);
    assert_eq!(a.try_cmp(&b, 1)?, Some(Less));
    assert_eq!(b.try_cmp(&a, 1)?, Some(Greater));
    assert_eq!(a.bounds(), b.bounds());
    Ok(())
}

#[test]
fn close_unequal_roots_do_not_round_to_equality() -> Test {
    let t = Q::new(1, 1 << 100)?;
    let a = root(p([1, 0, -2]), 1, 2)?;
    let b = root(P::new([Q::ONE, Q::ZERO, Q::from_integer(-2) - t]), 1, 2)?;
    assert_ne!(a, b);
    assert_eq!(a.try_cmp(&b, 16)?, None);
    assert_eq!(a.try_cmp(&b, 110)?, Some(Less));
    assert_eq!(b.try_cmp(&a, 110)?, Some(Greater));
    assert_eq!(a.bounds(), b.bounds());
    Ok(())
}

#[test]
fn large_defining_coefficients_and_repeated_roots() -> Test {
    let mut coeffs = vec![Q::ONE];
    coeffs.resize(A::MAX_DEGREE + 1, Q::ZERO);
    let x = root(P::new(coeffs.clone()), -1, 1)?;
    assert_eq!(x.multiplicity(), A::MAX_DEGREE);
    coeffs.push(Q::ZERO);
    let higher = root(P::new(coeffs), -1, 1)?;
    assert_eq!(higher.multiplicity(), 33);
    assert_eq!(higher, x);

    let big = BigUint::from(1u8) << A::MAX_COEFFICIENT_BITS as usize;
    let tiny = Q::from_ratio(BigInt::from(1u8), big)?;
    assert_eq!(
        root(P::new([tiny.clone(), Q::ZERO]), -1, 1)?,
        A::try_from(Q::ZERO)?
    );
    let big = tiny.checked_recip()?;
    assert_eq!(A::try_from(big.clone())?.bounds(), (&big, &big));
    let mut cs = Vec::new();
    for (base, power) in [(2u8, 400), (3, 250), (5, 180)] {
        let a = Q::from_ratio(BigInt::from(1u8), BigUint::from(base).pow(power))?;
        cs.push(a.clone());
        cs.push(-a * Q::new(1, 2)?);
    }
    // A positive even polynomial times x−1/2. Its common denominator
    // exceeds 1,024 bits despite every component fitting in 512 bits.
    let half = root(P::new(cs), 0, 1)?;
    assert_eq!(half, A::try_from(Q::new(1, 2)?)?);
    let mut exact = numkit::Context::UNLIMITED;
    assert_eq!(half.to_decimal(&mut exact), numkit::Decimal::new(5, 1));
    assert!(exact.status().is_empty());
    assert_eq!(x.checked_affine(&tiny, &Q::ONE)?, A::try_from(Q::ONE)?);
    let shifted = x.checked_affine(&Q::ONE, &tiny)?;
    assert_eq!(shifted, A::try_from(tiny)?);
    assert_eq!(shifted.multiplicity(), 32);
    Ok(())
}

#[test]
fn growing_midpoints_and_rational_cuts() -> Test {
    let eps = Q::from_integer(2).checked_powi(-4098)?;
    let hi = Q::from_integer(2) + &eps;
    let mut a = A::new(p([1, 0, -2]), Q::ZERO..=hi.clone())?;
    let b = A::new(p([1, 0, -2]) * p([1, -4]), Q::ZERO..=hi.clone())?;
    let c = A::new(p([10, 0, -21]), Q::ZERO..=hi.clone())?;
    assert_eq!(a.try_cmp(&b, 0)?, Some(Equal));
    assert_eq!(a.try_cmp(&c, 2)?, None);
    assert_eq!(a.try_cmp(&c, 3)?, None);
    assert_eq!(a.try_cmp(&c, 5)?, Some(Less));
    assert_eq!(c.bounds(), (&Q::ZERO, &hi));
    assert_eq!(a.try_cmp_rational(&eps)?, Greater);
    assert_eq!(a.try_cmp_rational(&(Q::from_integer(2) - eps))?, Less);
    assert_eq!(a.try_cmp(&b, u32::MAX)?, Some(Equal));
    assert_eq!(a.bounds(), (&Q::ZERO, &hi));
    a.refine(3)?;
    assert_eq!(a.bounds(), (&(&hi * Q::new(5, 8)?), &(&hi * Q::new(3, 4)?)));
    assert_eq!(a, b);
    Ok(())
}

#[test]
fn separation_after_4097_splits() -> Test {
    // After 4096 bisections both roots remain strictly inside [0, 4].
    let hi = Q::from_integer(2).checked_powi(4098)?;
    let mut a = A::new(p([1, -1]), Q::ZERO..=hi.clone())?;
    let b = A::new(p([1, -2]), Q::ZERO..=hi.clone())?;
    assert_eq!(a.try_cmp(&b, 4096)?, None);
    assert_eq!(a.try_cmp(&b, 4097)?, Some(Less));
    assert_eq!(a.bounds(), (&Q::ZERO, &hi));
    assert_eq!(b.bounds(), a.bounds());
    a.refine(u32::MAX)?;
    assert_eq!(a.bounds(), (&Q::ONE, &Q::ONE));
    Ok(())
}

#[test]
fn wide_isolators_round_and_transform_exactly() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Context, Rounding};
    let big = Q::from_integer(2).checked_powi(4098)?;
    let tiny = big.checked_recip()?;
    let f = p([1, 0, -2]);
    let wide = A::new(f.clone(), tiny.clone()..=big.clone())?;
    let narrow = root(f, 1, 2)?;
    for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
        assert_eq!(wide.to_f64_round(mode), narrow.to_f64_round(mode));
        let mut a = Context::new(38)?.with_rounding(mode);
        let mut b = a;
        assert_eq!(wide.to_decimal(&mut a), narrow.to_decimal(&mut b));
        assert_eq!(a.status(), b.status());
    }
    assert_eq!(wide.checked_recip()?, narrow.checked_recip()?);
    assert_eq!(
        wide.checked_affine(&-Q::ONE, &Q::ONE)?,
        narrow.checked_affine(&-Q::ONE, &Q::ONE)?
    );
    // The positive product interval excludes the negative conjugate.
    assert_eq!(
        wide.checked_mul(&narrow, 0)?,
        Some(A::try_from(Q::from_integer(2))?)
    );
    assert_eq!(wide.bounds(), (&tiny, &big));
    Ok(())
}

#[test]
fn affine_change_of_variable() -> Test {
    let q = p([1, 0, -2]);
    let x = root(&q * &q, 1, 2)?;
    let y = x.checked_affine(&Q::new(-3, 2)?, &Q::new(1, 4)?)?;
    // y = 1/4 - 3√2/2, so (4y - 1)² = 72.
    let expected = root(p([16, -8, -71]), -2, -1)?;
    assert_eq!(y, expected);
    assert_eq!(y.bounds(), (&Q::new(-11, 4)?, &Q::new(-5, 4)?));
    assert_eq!(y.multiplicity(), 2);
    let z = y.checked_affine(&Q::new(-2, 3)?, &Q::new(1, 6)?)?;
    assert_eq!(z, x);
    let shift = Q::new(3, 7)?;
    let constant = x.checked_affine(&Q::ZERO, &shift)?;
    assert_eq!(constant.bounds(), (&shift, &shift));
    assert_eq!(constant.multiplicity(), 1);
    assert_eq!(constant.polynomial(), &P::new([Q::ONE, -shift]));

    // The transformed polynomial has coefficients larger than 512 bits.
    let scale = Q::from_ratio(BigInt::from(1u8), BigUint::from(1u8) << 300usize)?;
    let scaled = x.checked_affine(&scale, &Q::ZERO)?;
    assert_eq!(scaled.checked_affine(&scale.checked_recip()?, &Q::ZERO)?, x);
    assert_eq!(x.bounds(), (&Q::ONE, &Q::from_integer(2)));
    Ok(())
}

#[test]
fn reciprocal_across_zero_and_missing_constant_terms() -> Test {
    for (lo, hi, a, b) in [(-1, 2, 0, 1), (-2, 1, -1, 0), (0, 2, 0, 1), (-2, 0, -1, 0)] {
        let x = root(p([1, 0, -2]), lo, hi)?;
        let inverse = x.checked_recip()?;
        assert_eq!(inverse, root(p([2, 0, -1]), a, b)?);
        assert_eq!(inverse.checked_recip()?, x);
    }
    let q = p([1, 0, -2]);
    let x = root(&q * &q * p([1, 0, 0]), 1, 2)?;
    let y = x.checked_recip()?;
    assert_eq!(y.polynomial().degree(), Some(4));
    assert_eq!(y.multiplicity(), 2);
    assert_eq!(y, root(p([2, 0, -1]), 0, 1)?);
    assert_eq!(y.checked_recip()?, x);
    for lo in [-1, 0] {
        let z = root(p([1, 0, 0]), lo, 1)?;
        assert_eq!(z.checked_recip(), Err(ConversionError::DivisionByZero));
    }
    Ok(())
}

#[test]
fn integer_polynomial_oracle_for_rational_maps() -> Test {
    // Repeated root k/3, an unrelated quadratic and a nonintegral scale.
    // y = (a/2)(k/3) + b/5 solves 30y - (5ak + 6b) = 0.
    let mut count = 0;
    for k in -4..=4 {
        let t = p([3, -k]);
        let x = root(&t * &t * p([1, 0, 1]), -2, 2)?;
        for a in -2..=2 {
            for b in -2..=2 {
                let y = x.checked_affine(&Q::new(a, 2)?, &Q::new(b, 5)?)?;
                let c = 5 * a * k + 6 * b;
                assert_eq!(y, root(p([30, -c]), -2, 2)?);
                assert_eq!(y.try_cmp_rational(&Q::new(c, 30)?)?, Equal);
                if c == 0 {
                    assert_eq!(y.checked_recip(), Err(ConversionError::DivisionByZero));
                } else {
                    let r = y.checked_recip()?;
                    assert_eq!(r, root(p([c, -30]), -30, 30)?);
                    assert_eq!(r.checked_recip()?, y);
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 225);
    Ok(())
}
