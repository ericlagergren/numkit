//! Bounded complex arithmetic over exact real algebraic roots.
#![cfg(feature = "alloc")]

use numkit::{
    AlgebraicReal as A, Complex, ConversionError, Rational as Q, RationalPolynomial as P,
};

type Test = Result<(), ConversionError>;
type Z = Complex<A>;

fn q(x: i128) -> Q {
    Q::from_integer(x)
}

fn p<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(q))
}

fn root(poly: P, a: i128, b: i128) -> Result<A, ConversionError> {
    A::new(poly, q(a)..=q(b))
}

fn exact<T>(value: Result<Option<T>, ConversionError>) -> Result<T, ConversionError> {
    value?.ok_or(ConversionError::Invalid)
}

fn embed(z: Complex<Q>) -> Result<Z, ConversionError> {
    Ok(Z::new(A::try_from(z.re)?, A::try_from(z.im)?))
}

fn gaussian(a: i128, b: i128) -> Result<Z, ConversionError> {
    embed(Complex::new(q(a), q(b)))
}

#[test]
fn rational_grid_and_existing_method_inference() -> Test {
    for a in -1..=1 {
        for b in -1..=1 {
            let x = Complex::new(Q::new(a, 2)?, Q::new(b, 3)?);
            let z = embed(x.clone())?;
            assert_eq!(z.try_conj()?, embed(Complex::conj(x.clone()))?);
            assert_eq!(
                exact(z.try_norm_sqr(0))?,
                A::try_from(Complex::norm_sqr(&x))?
            );
            for c in -1..=1 {
                for d in -1..=1 {
                    let y = Complex::new(Q::new(c, 5)?, Q::new(d, 7)?);
                    let w = embed(y.clone())?;
                    assert_eq!(exact(z.try_add(&w, 0))?, embed(&x + &y)?);
                    assert_eq!(exact(z.try_sub(&w, 0))?, embed(&x - &y)?);
                    assert_eq!(exact(z.try_mul(&w, 0))?, embed(&x * &y)?);
                    // Keep Complex::checked_div usable without a type argument.
                    let expected = Complex::checked_div(&x, &y).and_then(embed);
                    assert_eq!(exact(z.try_div(&w, 0)), expected);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn exact_independent_radicals() -> Test {
    let x = root(p([1, 0, -2]), 1, 2)?;
    let y = root(p([1, 0, -3]), 1, 2)?;
    let z = Z::new(x, y);
    let w = z.try_conj()?;
    assert_eq!(w.try_conj()?, z);
    assert_eq!(exact(z.try_mul(&w, 32))?, gaussian(5, 0)?);
    assert_eq!(exact(w.try_norm_sqr(0))?, A::try_from(q(5))?);
    let square = Z::new(A::try_from(q(-1))?, root(p([1, 0, -24]), 4, 5)?);
    assert_eq!(exact(z.try_mul(&z, 32))?, square);
    // z / conj(z) = (-1 + 2√6 i)/5.
    let expected = Z::new(A::try_from(Q::new(-1, 5)?)?, root(p([25, 0, -24]), 0, 1)?);
    assert_eq!(exact(z.try_div(&w, 32))?, expected);
    assert_eq!(exact(w.try_div(&z, 32))?, expected.try_conj()?);
    Ok(())
}

#[test]
fn signed_quotients_with_distinct_polynomials() -> Test {
    let f = p([1, 0, -2]);
    let g = p([1, 0, -3]);
    let x = root(f.clone(), -1, 2)?;
    let y = root(g.clone(), -1, 2)?;
    let repeated = root(&g * &g, 1, 2)?;
    let z = Z::new(x.clone(), y.clone());
    let same = Z::new(root(&f * &f, 1, 2)?, repeated.clone());
    assert_eq!(same, z);
    assert_eq!(exact(z.try_div(&same, 0))?, gaussian(1, 0)?);
    assert_eq!(exact(z.try_sub(&same, 0))?, gaussian(0, 0)?);

    // (√2 + √3 i) / (√3 + √2 i) = (2√6 + i)/5.
    let w = Z::new(repeated, x);
    let expected = Z::new(root(p([25, 0, -24]), 0, 1)?, A::try_from(Q::new(1, 5)?)?);
    assert_eq!(exact(z.try_div(&w, 64))?, expected);
    assert_eq!(exact(w.try_div(&z, 64))?, expected.try_conj()?);
    // Both components of the divisor can straddle zero.
    let unit = gaussian(1, 0)?;
    let inverse = Z::new(root(p([25, 0, -2]), 0, 1)?, root(p([25, 0, -3]), -1, 0)?);
    assert_eq!(exact(unit.try_div(&z, 64))?, inverse);
    Ok(())
}

#[test]
fn unresolved_component_and_thresholds_leave_inputs_alone() -> Test {
    let x = root(p([1, 0, -2]), 1, 2)?;
    let y = root(p([1, 0, -3]), 1, 2)?;
    let z = Z::new(x.clone(), y.clone());
    let w = gaussian(1, 1)?;
    assert_eq!(z.try_mul(&w, 0)?, None);
    assert_eq!(z.try_div(&w, 0)?, None);
    let f = p([1, 0, -10, 0, 1]);
    let product = Z::new(root(f.clone(), -1, 0)?, root(f, 3, 4)?);
    assert_eq!(exact(z.try_mul(&w, 16))?, product);
    let g = p([16, 0, -40, 0, 1]);
    let quotient = Z::new(root(g.clone(), 1, 2)?, root(g, 0, 1)?);
    assert_eq!(exact(z.try_div(&w, 16))?, quotient);
    let r = Z::new(x.clone(), x.clone());
    assert_eq!(z.try_sub(&r, 0)?, None);
    assert_eq!(z.try_add(&r.try_conj()?, 0)?, None);
    assert_eq!(z.re.bounds(), x.bounds());
    assert_eq!(z.im.bounds(), y.bounds());

    // The other real root -3/2 maps to 9/4 under squaring.
    // Four bisections separate its image from 2 for each component.
    let t = root(p([1, 0, -2]) * p([2, 3]), 1, 2)?;
    let u = Z::new(t.clone(), t);
    assert_eq!(u.try_norm_sqr(3)?, None);
    assert_eq!(exact(u.try_norm_sqr(4))?, A::try_from(q(4))?);
    Ok(())
}

#[test]
fn division_by_zero_checks_the_roots() -> Test {
    let zero = root(p([1, 0, 1, 0]), -2, 3)?;
    let z = Z::new(zero.clone(), zero);
    assert_eq!(z, gaussian(0, 0)?);
    let one = gaussian(1, 0)?;
    for x in [&z, &one] {
        assert_eq!(x.try_div(&z, 0), Err(ConversionError::DivisionByZero));
    }

    // Squaring this component needs a 1001-bit coefficient.
    let big = q(2).checked_powi(500)?;
    let reciprocal = big.checked_recip()?;
    let axis = embed(Complex::new(Q::ZERO, big.clone()))?;
    assert_eq!(
        exact(axis.try_norm_sqr(0))?,
        A::try_from(q(2).checked_powi(1000)?)?
    );
    assert_eq!(
        exact(one.try_div(&axis, 0))?,
        embed(Complex::new(Q::ZERO, -&reciprocal))?
    );
    let real = embed(Complex::new(big.clone(), Q::ZERO))?;
    assert_eq!(
        exact(one.try_div(&real, 0))?,
        embed(Complex::new(reciprocal, Q::ZERO))?
    );
    let w = embed(Complex::new(big.clone(), big))?;
    assert_eq!(w.try_div(&z, 0), Err(ConversionError::DivisionByZero));
    assert_eq!(exact(z.try_div(&w, 0))?, z);
    assert_eq!(exact(w.try_div(&w, 0))?, one);
    let half = q(2).checked_powi(-501)?;
    assert_eq!(
        exact(one.try_div(&w, 0))?,
        embed(Complex::new(half.clone(), -half))?
    );
    Ok(())
}

#[test]
fn powers_and_degree_growth() -> Test {
    let x = root(p([1, 0, 0, 0, 0, 0, -2]), 1, 2)?;
    let y = root(p([1, 0, 0, 0, 0, 0, -3]), 1, 2)?;
    let zero = A::try_from(Q::ZERO)?;
    let z = Z::new(x, zero.clone());
    let w = Z::new(y, zero.clone());
    for result in [
        z.try_add(&w, 8),
        z.try_sub(&w, 8),
        z.try_mul(&w, 8),
        z.try_div(&w, 8),
    ] {
        let result = exact(result)?;
        assert_eq!(result.re.polynomial().degree(), Some(36));
        assert_eq!(result.im, zero);
    }
    let square = root(p([1, 0, 0, -2]), 1, 2)?;
    assert_eq!(exact(z.try_norm_sqr(0))?, square);
    assert_eq!(exact(z.try_mul(&z, 0))?, Z::new(square, zero));

    // For u=1+ix the ordinary cross sum x+x and the product x*(-x)
    // would each need degree 36. Both have direct formulas.
    let u = Z::new(A::try_from(Q::ONE)?, z.re);
    let expected = Z::new(
        root(p([1, -3, 3, 1]), -1, 0)?,
        root(p([1, 0, 0, 0, 0, 0, -128]), 2, 3)?,
    );
    assert_eq!(exact(u.try_mul(&u, 0))?, expected);
    let norm = root(p([1, -3, 3, -3]), 2, 3)?;
    assert_eq!(
        exact(u.try_mul(&u.try_conj()?, 0))?,
        Z::new(norm, A::try_from(Q::ZERO)?)
    );
    Ok(())
}

#[test]
fn full_scalar_budget_keeps_shortcuts_and_domain_errors() -> Test {
    let z = gaussian(0, 0)?;
    let steps = u32::MAX;
    assert_eq!(exact(z.try_norm_sqr(steps))?, z.re);
    assert_eq!(exact(z.try_add(&z, steps))?, z);
    assert_eq!(exact(z.try_sub(&z, steps))?, z);
    assert_eq!(exact(z.try_mul(&z, steps))?, z);
    assert_eq!(z.try_div(&z, steps), Err(ConversionError::DivisionByZero));
    let w = gaussian(1, 2)?;
    assert_eq!(exact(w.try_div(&w, steps))?, gaussian(1, 0)?);
    Ok(())
}
