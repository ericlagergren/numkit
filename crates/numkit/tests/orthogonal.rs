//! Compare exact recurrence values with symbolic polynomials and independent identities.
#![cfg(feature = "alloc")]

use numkit::{
    ConversionError, Rational as R,
    orthogonal::{
        MAX_DEGREE, chebyshev_t, chebyshev_u, generalized_laguerre, hermite_h, hermite_he, jacobi,
        laguerre, legendre,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn symbolic_references() -> Test {
    let a = R::new(-1, 3)?;
    let b = R::new(-2, 3)?;
    let mut count = 0;
    for row in include_str!("orthogonal.txt").lines() {
        let mut parts = row.split_whitespace();
        let n = parts.next().unwrap().parse::<u32>()?;
        let x = parts.next().unwrap().parse::<R>()?;
        for result in [
            chebyshev_t(n, &x)?,
            chebyshev_u(n, &x)?,
            legendre(n, &x)?,
            hermite_h(n, &x)?,
            hermite_he(n, &x)?,
            laguerre(n, &x)?,
            generalized_laguerre(n, &a, &x)?,
            jacobi(n, &a, &b, &x)?,
            jacobi(n, &R::new(3, 2)?, &R::new(5, 7)?, &x)?,
        ] {
            let expected = parts.next().unwrap().parse::<R>()?;
            assert_eq!(result, expected, "n={n}, x={x}");
            count += 1;
        }
        assert!(parts.next().is_none());
    }
    assert_eq!(count, 360);
    Ok(())
}

#[test]
fn normalizations_symmetry_and_reductions() -> Test {
    let x = R::new(5, 13)?;
    let a = R::new(3, 4)?;
    let b = R::new(-1, 2)?;
    let mut jacobi_at_one = R::ONE;
    for n in 0..=16 {
        assert_eq!(legendre(n, &R::ONE)?, R::ONE);
        assert_eq!(chebyshev_u(n, &R::ONE)?, R::from_integer(i128::from(n) + 1));
        assert_eq!(laguerre(n, &R::ZERO)?, R::ONE);
        assert_eq!(jacobi(n, &R::ZERO, &R::ZERO, &x)?, legendre(n, &x)?);
        assert_eq!(jacobi(n, &a, &b, &R::ONE)?, jacobi_at_one);
        let swapped = jacobi(n, &b, &a, &(-x.clone()))?;
        assert_eq!(
            jacobi(n, &a, &b, &x)?,
            if n % 2 == 0 { swapped } else { -swapped }
        );
        let k = R::from_integer(i128::from(n) + 1);
        jacobi_at_one *= (&a + &k).checked_div(&k)?;
    }
    Ok(())
}

#[test]
fn exact_low_degree_and_large_denominator() -> Test {
    let x = R::from_integer(2).checked_div(&R::from_integer(i128::MAX))?;
    let x2 = &x * &x;
    assert_eq!(chebyshev_t(2, &x)?, R::from_integer(2) * &x2 - R::ONE);
    assert_eq!(
        hermite_h(2, &x)?,
        R::from_integer(4) * &x2 - R::from_integer(2)
    );
    assert_eq!(hermite_he(2, &x)?, &x2 - R::ONE);
    assert_eq!(legendre(2, &x)?, R::new(3, 2)? * &x2 - R::new(1, 2)?);
    assert_eq!(laguerre(2, &x)?, R::ONE - (&x + &x) + x2 * R::new(1, 2)?);
    Ok(())
}

#[test]
fn domain_and_budget() -> Test {
    for a in [-R::ONE, R::new(-3, 2)?] {
        for n in [0, 3] {
            assert_eq!(
                jacobi(n, &a, &R::ZERO, &R::ZERO),
                Err(ConversionError::Invalid)
            );
            assert_eq!(
                jacobi(n, &R::ZERO, &a, &R::ZERO),
                Err(ConversionError::Invalid)
            );
            assert_eq!(
                generalized_laguerre(n, &a, &R::ONE),
                Err(ConversionError::Invalid)
            );
        }
    }
    assert_eq!(chebyshev_t(MAX_DEGREE, &R::ONE)?, R::ONE);
    for n in [MAX_DEGREE + 1, u32::MAX] {
        for f in [
            chebyshev_t,
            chebyshev_u,
            legendre,
            laguerre,
            hermite_h,
            hermite_he,
        ] {
            assert_eq!(f(n, &R::ZERO), Err(ConversionError::Range));
        }
        assert_eq!(
            jacobi(n, &R::ZERO, &R::ONE, &R::ONE),
            Err(ConversionError::Range)
        );
    }
    Ok(())
}
