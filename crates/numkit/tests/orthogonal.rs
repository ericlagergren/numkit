//! Compare exact recurrence values with symbolic polynomials and independent identities.
#![cfg(feature = "solve")]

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
fn domain_before_endpoint_shortcuts() -> Test {
    for a in [-R::ONE, R::new(-3, 2)?] {
        for n in [0, 3, u32::MAX] {
            for x in [R::ONE, -R::ONE] {
                assert_eq!(jacobi(n, &a, &R::ZERO, &x), Err(ConversionError::Invalid));
                assert_eq!(jacobi(n, &R::ZERO, &a, &x), Err(ConversionError::Invalid));
            }
            assert_eq!(
                generalized_laguerre(n, &a, &R::ZERO),
                Err(ConversionError::Invalid)
            );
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
    Ok(())
}

#[test]
fn chebyshev_max_index() -> Test {
    let n = u32::MAX;
    let end = R::from_integer(1_i128 << 32);
    // n = 3 mod 6 and n = 3 mod 4. Use the trigonometric definitions
    // at π/3, 2π/3 and π/2, then the two endpoint limits.
    for (x, t, u) in [
        (R::ZERO, R::ZERO, R::ZERO),
        (R::new(1, 2)?, -R::ONE, -R::ONE),
        (R::new(-1, 2)?, R::ONE, R::ONE),
        (R::ONE, R::ONE, end.clone()),
        (-R::ONE, -R::ONE, -end),
    ] {
        assert_eq!(chebyshev_t(n, &x)?, t);
        assert_eq!(chebyshev_u(n, &x)?, u);
    }
    assert_eq!(chebyshev_t(n - 1, &R::ZERO)?, -R::ONE);
    assert_eq!(chebyshev_u(n - 1, &R::ZERO)?, -R::ONE);
    Ok(())
}

#[test]
fn chebyshev_large_degree_closed_form() -> Test {
    // x = (a + 1/a)/2 with a = 2.
    let n = MAX_DEGREE + 1;
    let x = R::new(5, 4)?;
    let a = R::from_integer(2);
    let p = a.checked_powi(i32::try_from(n)?)?;
    let q = p.checked_recip()?;
    assert_eq!(chebyshev_t(n, &x)?, (&p + &q) * R::new(1, 2)?);
    assert_eq!(
        chebyshev_u(n, &x)?,
        (a * p - R::new(1, 2)? * q) * R::new(2, 3)?
    );
    Ok(())
}

#[cfg(target_pointer_width = "32")]
#[test]
fn chebyshev_storage_limit() -> Test {
    for x in [R::new(1, 33)?, R::from_integer(-32)] {
        assert_eq!(chebyshev_t(u32::MAX, &x), Err(ConversionError::Range));
        assert_eq!(chebyshev_u(u32::MAX, &x), Err(ConversionError::Range));
    }
    Ok(())
}

#[test]
fn chebyshev_sparse_basis_at_old_limit() -> Test {
    let n = MAX_DEGREE;
    let mut coefficients = vec![R::ZERO; n as usize + 1];
    coefficients[0] = R::ONE;
    let series = numkit::orthogonal::ChebyshevSeries::new(&coefficients)?;
    let x = R::new(-1, 2)?;
    let slope = R::from_integer(i128::from(n)) * chebyshev_u(n - 1, &x)?;
    assert_eq!(
        series.evaluate_with_derivative(&x),
        (chebyshev_t(n, &x)?, slope)
    );
    Ok(())
}

#[test]
fn parity_and_endpoints_at_maximum_degree() -> Test {
    let n = u32::MAX;
    let two = R::from_integer(2);
    let a = R::new(-1, 3)?;
    for f in [legendre, hermite_h, hermite_he] {
        assert_eq!(f(n, &R::ZERO)?, R::ZERO);
    }
    assert_eq!(jacobi(n, &a, &a, &R::ZERO)?, R::ZERO);
    assert_eq!(legendre(n, &R::ONE)?, R::ONE);
    assert_eq!(legendre(n, &-R::ONE)?, -R::ONE);
    assert_eq!(legendre(n - 1, &-R::ONE)?, R::ONE);
    assert_eq!(laguerre(n, &R::ZERO)?, R::ONE);
    // Binomial(n+2, 2) requires both n+1 and n+2 to exceed u32.
    let k = i128::from(n);
    let expected = R::from_integer((k + 1) * (k + 2) / 2);
    assert_eq!(generalized_laguerre(n, &two, &R::ZERO)?, expected);
    assert_eq!(jacobi(n, &two, &a, &R::ONE)?, expected);
    assert_eq!(jacobi(n, &a, &two, &-R::ONE)?, -expected);
    assert_eq!(jacobi(n - 1, &a, &R::ONE, &-R::ONE)?, R::from_integer(k));
    Ok(())
}

#[test]
fn endpoint_with_wide_parameter() -> Test {
    let a = R::from_integer(i128::MAX);
    let expected = &a + R::ONE;
    assert_eq!(generalized_laguerre(1, &a, &R::ZERO)?, expected);
    assert_eq!(jacobi(1, &R::ZERO, &a, &-R::ONE)?, -expected);
    Ok(())
}

#[test]
fn hermite_even_beyond_old_limit() -> Test {
    // He₂ₘ(0) = (−1)ᵐ (2m−1)!! and H₂ₘ(0) = 2ᵐ He₂ₘ(0).
    let n = MAX_DEGREE + 2;
    let mut odds = numkit::BigUint::ONE;
    for k in (1..n).step_by(2) {
        odds *= k;
    }
    let signed = -numkit::BigInt::from(odds);
    assert_eq!(
        hermite_he(n, &R::ZERO)?.into_parts(),
        (signed.clone(), numkit::BigUint::ONE)
    );
    assert_eq!(
        hermite_h(n, &R::ZERO)?.into_parts(),
        (signed << (n / 2), numkit::BigUint::ONE)
    );
    Ok(())
}

#[test]
#[cfg(target_pointer_width = "32")]
fn hermite_even_storage_limit() {
    for f in [hermite_h, hermite_he] {
        assert_eq!(f(u32::MAX - 1, &R::ZERO), Err(ConversionError::Range));
    }
}
