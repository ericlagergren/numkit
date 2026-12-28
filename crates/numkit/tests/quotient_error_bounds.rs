//! Maximum-error certificates for supplied rational approximants.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Rational as Q, RationalPolynomial as P};

type Test = Result<(), ConversionError>;

fn poly<const N: usize>(a: [i128; N]) -> P {
    P::new(a.map(Q::from_integer))
}

fn pow2(n: i32) -> Result<Q, ConversionError> {
    Q::from_integer(2).checked_powi(n)
}

#[test]
fn pade_on_translated_domain_and_singletons() -> Test {
    let f = P::new([Q::new(1, 2)?, Q::ONE, Q::ONE]);
    let (p, q) = f.pade(1, 1)?;
    // x³/(4−2x) increases from zero to 1/2 on [0, 1].
    for shift in [Q::ZERO, Q::from_integer(10).checked_powi(20)?] {
        let t = P::new([Q::ONE, -&shift]);
        let domain = shift.clone()..=(&shift + Q::ONE);
        let b = f
            .compose(&t)
            .quotient_error_bounds(&p.compose(&t), &q.compose(&t), domain, 0)?;
        assert_eq!(b, Q::new(1, 2)?..=Q::new(1, 2)?);
    }
    let a = Q::new(1, 2)?;
    let b = f.quotient_error_bounds(&p, &q, a.clone()..=a, 128)?;
    assert_eq!(b, Q::new(1, 24)?..=Q::new(1, 24)?);
    let two = Q::from_integer(2);
    assert_eq!(
        f.quotient_error_bounds(&p, &q, two.clone()..=two, 0),
        Err(ConversionError::DivisionByZero)
    );
    Ok(())
}

#[test]
fn all_denominator_zeros_including_removable_ones_are_rejected() -> Test {
    let domain = -Q::ONE..=Q::ONE;
    let tangent = poly([16, -8, 1]);
    let pair = poly([4, 0, -3]);
    let f = poly([2, -5]);
    for q in [
        P::ZERO,
        poly([1, 1]),
        poly([1, -1]),
        poly([1, 0]),
        tangent,
        &pair * &pair,
    ] {
        for p in [poly([1]), P::ZERO, &f * &q] {
            assert_eq!(
                f.quotient_error_bounds(&p, &q, domain.clone(), 0),
                Err(ConversionError::DivisionByZero)
            );
        }
    }
    let safe = poly([4, -4, 2]);
    let p = &f * &safe;
    assert_eq!(
        f.quotient_error_bounds(&p, &safe, domain, 128)?,
        Q::ZERO..=Q::ZERO
    );
    Ok(())
}

#[test]
fn all_samples_vanish_and_joint_rescaling_preserves_the_bracket() -> Test {
    // (x − x³)/(4x² − 4x + 2). SymPy isolates both roots of
    // −4x⁴ + 8x³ − 10x² + 2 on [−1,1] to width 2^−240.
    // The larger error is at x ≈ 0.5405677020628606.
    let p = poly([-1, 0, 1, 0]);
    let q = poly([4, -4, 2]);
    for scale in [Q::ONE, -Q::ONE, Q::new(-3, 7)?, pow2(-250)?, pow2(251)?] {
        let factor = P::new([scale]);
        let (p, q) = (&p * &factor, &q * &factor);
        for (steps, k) in [
            (0, 1),
            (8, 486),
            (20, 1992841),
            (64, 35058437837294538948i128),
        ] {
            let b = P::ZERO.quotient_error_bounds(&p, &q, -Q::ONE..=Q::ONE, steps)?;
            let d = 5u128 << steps;
            assert_eq!(b, Q::new(k, d)?..=Q::new(k + 1, d)?);
        }
    }
    Ok(())
}

#[test]
fn degree_loss_and_nonconstant_target() -> Test {
    let q = poly([4, 0, 2]);
    let target = poly([5, -3]);
    for sign in [1, -1] {
        // Error magnitude |(4x²−1)/(4x²+2)|. At trial level 1
        // one of R ± Q reduces to a nonzero constant.
        let p = &q * &target + poly([4 * sign, 0, -sign]);
        for steps in [0, 1, 128] {
            let b = target.quotient_error_bounds(&p, &q, -Q::ONE..=Q::ONE, steps)?;
            let half = Q::new(1, 2)?;
            assert_eq!(b, half.clone()..=half + pow2(-(steps as i32))?);
        }
    }
    Ok(())
}

#[test]
fn expansion_contacts_and_last_allowed_trial() -> Test {
    // q = (2x−1)² + ε. Maximum 1/ε at 1/2. First guess 2/(1+ε).
    let domain = -Q::ONE..=Q::ONE;
    for n in [0, 1, 31, 32] {
        let eps = pow2(-n)?;
        let q = P::new([Q::from_integer(4), Q::from_integer(-4), &eps + Q::ONE]);
        let b = P::ZERO.quotient_error_bounds(&poly([1]), &q, domain.clone(), 0);
        if n == 32 {
            assert_eq!(b, Err(ConversionError::Range));
        } else {
            let lo = if n == 0 {
                Q::ONE
            } else {
                pow2(n)?.checked_div(&(eps + Q::ONE))?
            };
            let b = b?;
            assert!(b.contains(&pow2(n)?));
            assert_eq!(b, lo.clone()..=&lo + &lo);
        }
    }
    Ok(())
}

#[test]
fn constant_denominators_match_polynomial_error_bounds() -> Test {
    let domain = Q::new(-1, 3)?..=Q::new(7, 5)?;
    let f = poly([1, 0, -2, 1]);
    let p = poly([1, -1]);
    let q = poly([-3]);
    let a = f.uniform_error_bounds(&p, domain.clone(), 32)?;
    let b = f.quotient_error_bounds(&(&p * &q), &q, domain, 32)?;
    assert_eq!(a, b);
    Ok(())
}

#[test]
fn input_and_centered_work_limits() -> Test {
    let one = poly([1]);
    let x = poly([1, 0]);
    let f = P::new(vec![Q::ONE; 16]);
    let domain = Q::ZERO..=Q::ONE;
    let range = Err(ConversionError::Range);
    f.quotient_error_bounds(&one, &poly([1, 1]), domain.clone(), 1)?;
    assert_eq!(
        f.quotient_error_bounds(&one, &poly([1, 0, 1]), domain.clone(), 0),
        range
    );
    for (p, q) in [
        (&one, &P::new(vec![Q::ONE; 18])),
        (&P::new(vec![Q::ONE; 18]), &one),
        (&one, &P::new([pow2(-256)?])),
    ] {
        assert_eq!(
            P::ZERO.quotient_error_bounds(p, q, domain.clone(), 0),
            range
        );
    }
    assert_eq!(
        x.quotient_error_bounds(&one, &one, domain.clone(), 129),
        range
    );
    assert_eq!(
        x.quotient_error_bounds(&one, &one, Q::ONE..=Q::ZERO, 0),
        Err(ConversionError::Invalid)
    );
    // Q = x + 1/2 on [0, 2^−k] needs a common denominator of 2^(k+1).
    let q = P::new([Q::ONE, Q::new(1, 2)?]);
    let p = P::new([Q::new(1, 4)?]);
    P::ZERO.quotient_error_bounds(&p, &q, Q::ZERO..=pow2(-254)?, 1)?;
    assert_eq!(
        P::ZERO.quotient_error_bounds(&p, &q, Q::ZERO..=pow2(-255)?, 0),
        range
    );
    // Clearing or scaling the input can also overflow the coefficient cap alone.
    let q = P::new([Q::ONE, pow2(255)?]);
    P::ZERO.quotient_error_bounds(&one, &q, -Q::ONE..=Q::ONE, 0)?;
    assert_eq!(P::ZERO.quotient_error_bounds(&one, &q, domain, 0), range);
    Ok(())
}
