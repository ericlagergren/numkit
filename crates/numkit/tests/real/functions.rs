//! Lazy tangent and hyperbolic functions at poles and precision limits.
use core::{cmp::Ordering, f64::consts::FRAC_PI_2};

use numkit::{
    Bid32, Decimal, Rounding,
    real::{Accuracy, Bounds, DecimalReal as Real, Limits, RealError, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn circular_reconstruction_respects_the_unit_range() -> Test {
    use numkit::{
        binary::Float,
        real::{Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        // At half a radian the series needs no doubling. At ±4096 the
        // argument is exact in both radices and needs thirteen doublings.
        for (angle, precision) in [(T::from(0.5), 1), (T::from(4096), 4), (T::from(-4096), 4)] {
            let x = Real::from_exact(angle)?;
            let sin = x.clone().sin();
            let cos = x.cos();
            let limits = Limits::new(precision);
            for (expr, maximum) in [(&sin + &cos, 2), (sin, 1), (cos, 1)] {
                let report = expr.evaluate(Accuracy::absolute(T::from(2 * maximum)), limits);
                assert_eq!(report.stop, Stop::Satisfied);
                assert_eq!(report.passes, 1);
                let range = Bounds::new(-T::from(maximum), T::from(maximum))?;
                assert!(range.encloses(report.result()?));
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()?;

    // Clipping only the final decimal sin(3) at two digits would give
    // [−0.84, 1]. Clipping each intermediate cosine brings the lower
    // endpoint up to −0.56, enough for the requested width on this pass.
    let report = Real::<Decimal>::from(3)
        .sin()
        .evaluate(Accuracy::absolute(Decimal::new(16, 1)), Limits::new(2));
    let bounds = report.result()?;
    // MPFR sin(3), rounded outward to 16 decimal places.
    assert!(bounds.encloses(Bounds::new(
        Decimal::new(1411200080598672, 16),
        Decimal::new(1411200080598673, 16)
    )?));
    Ok(())
}

#[test]
fn tangent_distinguishes_a_possible_pole_from_nearby_points() -> Test {
    let half_pi = Real::pi() / Real::from(2);
    let pole = half_pi.clone().tan().decide_sign(Limits::new(64));
    assert_eq!(pole.evaluation.stop, Stop::Error(RealError::Domain));
    assert_eq!(pole.evaluation.bounds, None);
    assert_eq!(pole.result(), Err(RealError::Domain));
    // This computed denominator is outside direct leaf recognition.
    let two = Real::from(1) + Real::from(1);
    assert_eq!(
        (Real::pi() / two).tan().sign(64),
        Err(RealError::Unresolved)
    );

    // The exact binary64 value lies just below π/2. MPFR 4.2.2 at 512
    // bits with mpfr_tan and mpfr_get_str (56 digits), both rounded
    // down for the lower endpoint and up for the upper endpoint.
    let x = Real::try_from(Decimal::from_f64(FRAC_PI_2).into_value())?;
    let y = x.tan();
    assert_eq!(y.sign(16), Err(RealError::Unresolved));
    let answer = y.enclose_with_limit(24, 128)?;
    let reference = Bounds::new(
        "16331239353195369755967737041528916530864068104910302897e-39".parse()?,
        "16331239353195369755967737041528916530864068104910302898e-39".parse()?,
    )?;
    assert!(answer.encloses(reference));
    let (lo, hi) = answer.as_bounds();
    assert!(hi - lo <= Decimal::new(1, 24));

    let right = (half_pi + Real::try_from(Decimal::new(1, 25))?).tan();
    assert_eq!(right.sign(64)?.value, Ordering::Less);
    Ok(())
}

#[test]
fn hyperbolic_functions_of_log_two() -> Test {
    // exp(ln 2) = 2 and exp(-ln 2) = 1/2.
    for sign in [-1, 1] {
        let x = Real::from(sign) * Real::from(2).ln();
        for (y, expected) in [
            (x.clone().sinh(), Decimal::new(i128::from(sign) * 75, 2)),
            (x.clone().cosh(), Decimal::new(125, 2)),
            (x.tanh(), Decimal::new(i128::from(sign) * 6, 1)),
        ] {
            assert!(y.enclose(50)?.contains(expected));
        }
    }
    Ok(())
}

#[test]
fn exact_signed_zeros_and_tiny_nonzero_arguments() -> Test {
    for value in [Decimal::ZERO, -Decimal::ZERO] {
        let x = Real::try_from(value.clone())?;
        for y in [x.clone().tan(), x.clone().sinh(), x.clone().tanh()] {
            let z = y.round_to::<Bid32>(Rounding::HalfEven, 8)?.value;
            assert!(z.is_zero());
            assert_eq!(z.is_sign_negative(), value.is_sign_negative());
        }
        assert_eq!(x.cosh().enclose(5)?, Bounds::singleton(Decimal::ONE)?);
    }

    // Resolving a small odd function relative to its argument does not
    // require as many significant digits as leading fractional zeros.
    let small = Decimal::new(-1, 200_000);
    let x = Real::try_from(small.clone())?;
    for y in [x.clone().tan(), x.clone().sinh(), x.tanh()] {
        let goal = Accuracy::relative(Decimal::new(1, 12));
        let bounds = y.evaluate(goal, Limits::new(32)).result()?;
        assert!(bounds.contains(small.clone()));
        assert!(!bounds.contains_zero());
    }
    Ok(())
}

#[test]
fn hyperbolic_tangent_at_the_reduction_limit() -> Test {
    let edge = Real::from(i32::MIN);
    for (x, limit) in [(edge.clone(), -Decimal::ONE), (-edge, Decimal::ONE)] {
        let y = x.tanh().enclose(12)?;
        assert!(Bounds::new(-Decimal::ONE, Decimal::ONE)?.encloses(y.clone()));
        assert!(y.contains(limit));
    }
    Ok(())
}

#[test]
fn work_reduction_and_domain_failures_remain_distinct() {
    for f in [Real::tan, Real::sinh, Real::cosh, Real::tanh] {
        let mut limits = Limits::new(64);
        limits.max_terms = 1;
        let report = f(Real::from(1)).evaluate(Accuracy::absolute(Decimal::ONE), limits);
        assert_eq!(report.stop, Stop::Work);
        assert_eq!(report.work.terms, 1);
        assert_eq!(report.bounds, None);

        assert_eq!(f(Real::from(0).ln()).enclose(3), Err(RealError::Domain));
    }
    let outside = -Real::from(i32::MIN) + Real::from(1);
    for f in [Real::tan, Real::sinh, Real::cosh] {
        assert_eq!(f(outside.clone()).enclose(3), Err(RealError::Limit));
    }
    assert!(outside.tanh().enclose(3).is_ok());
}

#[test]
fn inverse_endpoints_and_odd_symmetry() -> Test {
    for value in [Decimal::ZERO, -Decimal::ZERO] {
        let x = Real::try_from(value.clone())?;
        for y in [x.clone().asin(), x.atan()] {
            let z = y.round_to::<Bid32>(Rounding::HalfEven, 8)?.value;
            assert!(z.is_zero());
            assert_eq!(z.is_sign_negative(), value.is_sign_negative());
        }
    }
    let small = Decimal::new(-1, 200_000);
    let x = Real::try_from(small.clone())?;
    for y in [x.clone().asin(), x.atan()] {
        let goal = Accuracy::relative(Decimal::new(1, 12));
        let bounds = y.evaluate(goal, Limits::new(32)).result()?;
        assert!(bounds.contains(small.clone()));
        assert!(!bounds.contains_zero());
    }

    let one = Real::from(1);
    let pi = Real::pi();
    let half = &pi / Real::from(2);
    let quarter = &half / Real::from(2);
    for x in [
        one.clone().asin() - &half,
        (-&one).asin() + &half,
        one.clone().atan() - &quarter,
        (-&one).atan() + quarter,
        (-&one).acos() - &pi,
        Real::from(0).acos() - half,
    ] {
        assert!(x.enclose(34)?.contains_zero());
    }
    assert_eq!(one.acos().enclose(16)?, Bounds::singleton(Decimal::ZERO)?);
    Ok(())
}

#[test]
fn inverse_domain_proofs_and_work() -> Test {
    let outside = Real::from(1) + Real::try_from(Decimal::new(1, 42))?;
    for f in [Real::asin, Real::acos] {
        for x in [outside.clone(), -&outside] {
            let y = f(x);
            assert_eq!(y.enclose_with_limit(8, 16), Err(RealError::Unresolved));
            assert_eq!(y.enclose_with_limit(8, 64), Err(RealError::Domain));
        }
    }
    let mut limits = Limits::new(64);
    limits.max_terms = 1;
    for x in [
        Real::from(3).atan(),
        Real::from(1).asin(),
        Real::from(-1).acos(),
    ] {
        let report = x.evaluate(Accuracy::absolute(Decimal::ONE), limits);
        assert_eq!(report.stop, Stop::Work);
        assert_eq!(report.work.terms, 1);
        assert_eq!(report.bounds, None);
    }
    // The endpoint with a known zero needs no series work.
    limits.max_terms = 0;
    let report = Real::from(1)
        .acos()
        .evaluate(Accuracy::absolute(Decimal::ZERO), limits);
    assert_eq!(report.stop, Stop::Satisfied);
    assert_eq!(report.work.terms, 0);
    Ok(())
}
