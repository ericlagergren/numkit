//! Absolute width and cooperative refinement through the public Real API.
#![cfg(feature = "real")]

use core::fmt::Debug;

use numkit::{
    Context, ConversionError, Decimal, FloatContext, Rational, Rounding,
    binary::Float,
    real::{Accuracy, Bounds, Real, RealEndpoint, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

#[test]
fn absolute_tolerance_is_finite_nonnegative_and_outward() -> Test {
    let mut context = Context::new(3)?.with_rounding(Rounding::Floor);
    let range = Bounds::new(Decimal::new(-1, 4), Decimal::new(101, 2))?;
    let singleton = Bounds::new(Decimal::ONE, Decimal::ONE)?;
    for invalid in [-Decimal::ONE, Decimal::INFINITY, Decimal::NAN] {
        let goal = Accuracy::absolute(invalid);
        assert_eq!(
            goal.satisfied(&range, &mut context),
            Err(RealError::Arithmetic(ConversionError::Invalid))
        );
        assert_eq!(
            goal.satisfied(&singleton, &mut context),
            Err(RealError::Arithmetic(ConversionError::Invalid))
        );
    }
    let zero = Accuracy::absolute(Decimal::ZERO);
    assert!(zero.satisfied(&singleton, &mut context)?);
    assert!(!zero.satisfied(&range, &mut context)?);

    // The exact width is 1.0101. Rounding down to 1.01 would accept too soon.
    assert!(!Accuracy::absolute(Decimal::new(101, 2)).satisfied(&range, &mut context)?);
    assert!(Accuracy::absolute(Decimal::new(102, 2)).satisfied(&range, &mut context)?);
    let mut exact_width = Context::new(5)?;
    assert!(Accuracy::absolute(Decimal::new(10101, 4)).satisfied(&range, &mut exact_width)?);
    Ok(())
}

fn exponential_reference() -> Test<(Rational, Rational)> {
    // Consecutive alternating partial sums bound exp(-1/3) because the
    // terms shrink by a factor of 1/(3n) at step n.
    let mut term = Rational::ONE;
    let mut upper = term.clone();
    for n in 1..=64 {
        term = term.checked_div(&Rational::from_integer(-3 * n))?;
        upper += &term;
    }
    let lower = &upper + term.checked_div(&Rational::from_integer(-3 * 65))?;
    Ok((lower, upper))
}

fn check_width<T: RealEndpoint + Debug>(
    places: usize,
    tolerance: T,
    exact_tolerance: Rational,
    to_rational: fn(&T) -> Result<Rational, ConversionError>,
) -> Test {
    let (reference_lo, reference_hi) = exponential_reference()?;
    let width = |bounds: &Bounds<T>| -> Test<Rational> {
        let (lo, hi) = bounds.as_bounds();
        let (lo, hi) = (to_rational(lo)?, to_rational(hi)?);
        assert!(lo <= reference_lo && reference_hi <= hi);
        Ok(hi - lo)
    };

    let point = Real::<T>::from(Rational::new(-1, 3)?).exp();
    assert!(width(&point.enclose(places)?)? <= exact_tolerance);

    let goal = Accuracy::absolute(tolerance);
    let mut context = T::Context::new(256)?;
    let mut sliced = point.evaluator();
    let mut uninterrupted = point.evaluator();
    assert!(sliced.bounds().is_none());
    for pass in 0..8 {
        let prior = sliced.bounds().cloned();
        // This expression needs work on every pass tested here.
        assert!(!sliced.step_with_budget(0)?);
        assert_eq!(sliced.bounds(), prior.as_ref());
        let mut finished = false;
        for _ in 0..4096 {
            if sliced.step_with_budget(1)? {
                finished = true;
                break;
            }
            assert_eq!(sliced.bounds(), prior.as_ref());
        }
        assert!(finished, "one-unit slices did not finish pass {pass}");
        uninterrupted.step()?;
        assert_eq!(sliced.bounds(), uninterrupted.bounds());

        let bounds = sliced.bounds().ok_or("completed pass without bounds")?;
        if let Some(prior) = prior {
            assert!(prior.encloses(bounds.clone()));
        }
        let meets_target = width(bounds)? <= exact_tolerance;
        assert_eq!(goal.satisfied(bounds, &mut context)?, meets_target);
        if meets_target {
            assert!(pass > 0, "fixture must refine past the first pass");
            return Ok(());
        }
    }
    Err("the evaluator did not meet the absolute tolerance".into())
}

#[test]
fn decimal_width_and_sliced_refinement() -> Test {
    check_width(
        24,
        Decimal::new(1, 24),
        Rational::new(1, 10_i128.pow(24))?,
        Decimal::to_rational,
    )
}

#[test]
fn binary_width_and_sliced_refinement() -> Test {
    check_width(
        80,
        Float::unit(80)?,
        Rational::new(1, 1 << 80)?,
        Float::to_rational,
    )
}
