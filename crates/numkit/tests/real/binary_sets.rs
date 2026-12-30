//! Binary measurement, dependence, quadrature and branch-cut certificates.
use numkit::{
    Ball, BigUint, Complex, MAX_PRECISION, Rational,
    binary::Float as F,
    discrete::Binomial,
    real::{
        ArgumentRange, BinaryReal, BinarySet, Bounds, ComplexBoxArgument, ComplexBoxFunctions,
        ComplexBoxHyperbolic, ComplexBoxInverseSines, ComplexBoxInverseTangents, ComplexBoxLog,
        ComplexBoxPower, ComplexBoxTangents, LogRange, PartialRange, PowerRange, RealError,
        RealSet, SetImage, TaylorModel, TaylorStop, integrate_taylor,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn defined(image: SetImage<F>) -> Result<Bounds<F>, RealError> {
    match image {
        SetImage::Defined(x) => Ok(x),
        _ => Err(RealError::Domain),
    }
}

#[test]
fn original_measurement_and_partial_images() -> Test {
    let one = RealSet::from(Bounds::singleton(F::ONE)?);
    let unit = BinarySet::from(Ball::new(F::ZERO, F::ONE)?);
    assert_eq!(
        one.quotient_at(&unit, 8)?,
        SetImage::Partial(PartialRange::Split {
            left_upper: -F::ONE,
            right_lower: F::ONE,
        })
    );
    assert_eq!(
        unit.sqrt_at(8)?,
        SetImage::Partial(PartialRange::Bounded(Bounds::new(F::ZERO, F::ONE)?))
    );
    let touching = RealSet::from(Ball::new(F::from(0.75), F::from(0.25))?);
    assert!(matches!(touching.asin_at(48)?, SetImage::Defined(_)));
    assert!(matches!(
        touching.atanh_at(48)?,
        SetImage::Partial(PartialRange::AtLeast(_))
    ));
    let arc = RealSet::from(Bounds::new(F::ONE, F::from(2))?);
    assert_eq!(defined(arc.sin_at(64)?)?.as_bounds().1, &F::ONE);
    assert!(matches!(
        arc.tan_at(64)?,
        SetImage::Partial(PartialRange::Split { .. })
    ));
    assert_eq!(BinarySet::Empty.exp_at(8)?, SetImage::Empty);
    assert_eq!(one.ln_at(0), Err(RealError::Limit));
    Ok(())
}

#[test]
fn monotone_images_preserve_both_zero_signs() -> Test {
    let z = BinarySet::from(Bounds::new(-F::ZERO, F::ZERO)?);
    let target = numkit::binary::Context::new(24)?;
    for image in [
        z.exp_m1_at(24)?,
        z.ln_1p_at(24)?,
        z.asinh_at(24)?,
        z.atanh_at(24)?,
    ] {
        let b = defined(image)?;
        let (lo, hi) = b.as_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        assert_eq!(b.try_round_in(&target)?, None);
    }
    Ok(())
}

#[test]
fn precision_in_bits_and_native_exponents() -> Test {
    let two = RealSet::from(Bounds::singleton(F::from(2))?);
    assert_eq!(
        defined(two.sqrt_at(3)?)?,
        Bounds::new(F::from(1.25), F::from(1.5))?
    );
    for (image, value) in [
        (two.exp_at(96)?, BinaryReal::from(2).exp()),
        (two.ln_at(96)?, BinaryReal::from(2).ln()),
        (two.exp_m1_at(96)?, BinaryReal::from(2).exp_m1()),
        (two.ln_1p_at(96)?, BinaryReal::from(2).ln_1p()),
        (two.acosh_at(96)?, BinaryReal::from(2).acosh()),
    ] {
        let b = defined(image)?;
        assert!(b.encloses(value.enclose(144)?));
        let (lo, hi) = b.as_bounds();
        assert!(hi - lo <= F::from_parts(false, BigUint::ONE, -92)?);
    }
    let huge = F::from_parts(false, BigUint::ONE, MAX_PRECISION as i64 + 2)?;
    let x = BinarySet::from(Bounds::singleton(huge.clone())?);
    assert!(defined(x.square_at(32)?)?.contains(&huge * &huge));
    assert!(
        x.taylor(2, 32)?
            .ok_or(RealError::Domain)?
            .range()?
            .contains(huge)
    );
    Ok(())
}

#[test]
fn specialized_images_are_outward() -> Test {
    let zero = RealSet::from(Bounds::singleton(F::ZERO)?);
    let half = F::from(0.5);
    assert!(defined(zero.normal_cdf_at(64)?)?.contains(half.clone()));
    assert!(defined(zero.bessel_j_at(0, 64)?)?.contains(F::ONE));
    assert!(defined(zero.weibull_cdf_at(&F::ONE, &F::ONE, 64)?)?.contains(F::ZERO));
    let p = RealSet::from(Ball::new(half.clone(), F::ZERO)?);
    assert!(defined(p.regularized_beta_at(3, 3, 64)?)?.contains(half));
    let one = RealSet::from(Bounds::singleton(F::ONE)?);
    let q = defined(one.gamma_q_at(1, 3)?)?;
    assert_eq!(q, Bounds::new(F::from(0.3125), F::from(0.375))?);
    let crossing = RealSet::from(Ball::new(F::from(0.25), F::from(0.5))?);
    assert!(matches!(
        crossing.gamma_p_at(1, 40)?,
        SetImage::Partial(PartialRange::Bounded(_))
    ));
    assert_eq!(one.gamma_p_inv_at(1, 120), Err(RealError::Limit));
    Ok(())
}

#[test]
fn binomial_levels_straddle_an_exact_jump() -> Test {
    let law = Binomial::new(3, Rational::new(1, 2)?)?;
    let levels = BinarySet::from(Ball::new(
        F::from(0.5),
        F::from_parts(false, BigUint::ONE, -150)?,
    )?);
    let counts = SetImage::Defined(Bounds::new(F::ONE, F::from(2))?);
    assert_eq!(levels.binomial_quantile(&law)?, counts);
    assert_eq!(levels.binomial_isf(&law)?, counts);
    Ok(())
}

#[test]
fn dependence_and_integrals() -> Test {
    let x = RealSet::from(Bounds::new(F::ZERO, F::ONE)?);
    let a = x.affine()?;
    assert_eq!(
        defined(a.sub(&a)?.bounds_at(53)?)?,
        Bounds::singleton(F::ZERO)?
    );
    let [a, b, c] = [-1, 1, 0].map(|n| Ball::new(F::from(n), F::ZERO));
    let y = defined(x.polynomial_at(&[a?, b?, c?], 53, 1)?)?;
    assert_eq!(y, Bounds::new(F::ZERO, F::from(0.25))?);
    let t: TaylorModel<F> = x.taylor(4, 80)?.ok_or(RealError::Domain)?;
    assert_eq!(t.mul(&t.constant(F::ONE)?.sub(&t)?)?.range()?, y);
    let integral = integrate_taylor(&F::ZERO, &F::ONE, 4, 80, &F::from(0.001), 8, |t| t.mul(t))?;
    assert_eq!(integral.stop, TaylorStop::Target);
    assert_eq!(integral.bounds, t.mul(&t)?.integral()?);
    let (lo, hi) = integral.bounds.into_bounds();
    assert!(lo * F::from(3) <= F::ONE && hi * F::from(3) >= F::ONE);
    Ok(())
}

#[test]
fn taylor_remainders_cover_restricted_values() -> Test {
    let x = RealSet::from(Ball::new(F::ZERO, F::from(0.25))?);
    let t = x.taylor(8, 64)?.ok_or(RealError::Domain)?;
    let p = Bounds::singleton(F::from(0.25))?;
    let r = BinaryReal::from_exact(F::from(0.25))?;
    for (model, value) in [
        (t.exp()?, r.clone().exp()),
        (t.sin()?, r.clone().sin()),
        (t.tanh()?, r.clone().tanh()),
        (t.atan()?, r.clone().atan()),
        (t.asin()?, r.clone().asin()),
        (t.asinh()?, r.asinh()),
    ] {
        assert!(model.range_on(&p)?.encloses(value.enclose(100)?));
    }
    let u = t.add(&t.constant(F::ONE)?)?;
    assert!(u.sqrt()?.range()?.contains(F::ONE));
    assert!(u.ln()?.range()?.contains(F::ZERO));
    assert!(u.recip()?.range()?.contains(F::ONE));
    assert!(t.recip().is_err());
    Ok(())
}

#[test]
fn complex_images_and_cut_sides() -> Test {
    let zero = Ball::new(F::ZERO, F::ZERO)?;
    let origin = Complex::new(zero.clone(), zero.clone());
    let one = Complex::new(F::ONE, F::ZERO);
    assert!(origin.exp_at(53)?.contains(&one));
    assert!(origin.sin_at(53)?.contains_zero());
    assert!(origin.cosh_at(53)?.contains(&one));
    assert!(origin.tan_at(53)?.contains_zero());
    assert!(origin.asin_at(53)?.contains_zero());
    assert!(origin.atan_at(53)?.contains_zero());
    assert_eq!(origin.ln_at(53), Err(RealError::Domain));
    let cut = Complex::new(
        Ball::new(-F::ONE, F::ZERO)?,
        Ball::new(F::ZERO, F::from(0.125))?,
    );
    assert!(matches!(cut.arg_at(80)?, ArgumentRange::Split { .. }));
    assert!(matches!(cut.ln_at(80)?, LogRange::Split { .. }));
    let half = Complex::new(Ball::new(F::from(0.5), F::ZERO)?, zero);
    let root = cut.pow_at(&half, 80)?;
    assert!(matches!(root, PowerRange::Split { .. }));
    let z = root.hull();
    assert!(z.im.contains(F::ONE) && z.im.contains(-F::ONE));
    Ok(())
}

#[test]
fn specialized_rays_and_quantile_scaling() -> Test {
    let zero = BinarySet::from(Bounds::singleton(F::ZERO)?);
    assert_eq!(zero.digamma_at(64)?, SetImage::Undefined);
    assert!(defined(zero.dirichlet_beta_at(64)?)?.contains(F::from(0.5)));
    assert!(defined(zero.airy_ai_at(64)?)?.as_bounds().0 > &F::ZERO);

    let around_zero = BinarySet::from(Ball::new(F::ZERO, F::from(0.5))?);
    let SetImage::Partial(PartialRange::Split {
        left_upper,
        right_lower,
    }) = around_zero.digamma_at(3)?
    else {
        return Err("expected two disjoint digamma rays".into());
    };
    assert_eq!(left_upper, F::from(-1.75));
    assert_eq!(right_lower, F::from(0.03125));

    // For two degrees of freedom the chi-square median is 2 ln(2).
    let half = BinarySet::from(Bounds::singleton(F::from(0.5))?);
    let scale = F::from(2);
    let gamma = half.gamma_inv_at(&F::ONE, &scale, 48)?;
    assert_eq!(half.chi_square_isf_at(2, 48)?, gamma);
    let median = BinaryReal::from(2) * BinaryReal::from(2).ln();
    assert!(defined(gamma)?.encloses(median.enclose(80)?));
    Ok(())
}
