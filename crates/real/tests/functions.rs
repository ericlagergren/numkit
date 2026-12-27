//! Lazy tangent and hyperbolic functions at poles and precision limits.
use core::{cmp::Ordering, f64::consts::FRAC_PI_2};

use numkit::{Bid32, Decimal, Rounding};
use numkit_real::{Accuracy, Bounds, Limits, Real, RealError, Stop};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn tangent_distinguishes_a_possible_pole_from_nearby_points() -> Test {
    let half_pi = Real::pi() / Real::from(2);
    let pole = half_pi.clone().tan().decide_sign(Limits::new(64));
    assert_eq!(pole.evaluation.stop, Stop::Precision);
    assert_eq!(pole.evaluation.bounds, None);
    assert_eq!(pole.result(), Err(RealError::Unresolved));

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

        let outside = -Real::from(i32::MIN) + Real::from(1);
        assert_eq!(f(outside).enclose(3), Err(RealError::Limit));
        assert_eq!(f(Real::from(0).ln()).enclose(3), Err(RealError::Domain));
    }
}
