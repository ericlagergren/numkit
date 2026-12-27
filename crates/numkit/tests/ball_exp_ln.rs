//! Finite exponential and logarithm enclosures on every interchange word.

use core::fmt::Debug;

use numkit::{
    Ball, Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalExpRound, DecimalMean,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Interval, IntervalEndpoint, Rounding,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn check<T>() -> Test
where
    T: IntervalEndpoint + DecimalMean + DecimalExpRound + Debug,
{
    let one = Ball::new(T::ONE, T::ZERO)?;
    let zero = Ball::new(T::ZERO, T::ZERO)?;
    assert_eq!(zero.try_exp()?, one);
    assert_eq!(one.try_ln()?, zero);
    let two = Ball::new(T::parse_exact("2")?, T::ZERO)?;

    // Reference digits of exp(1) and ln(2) beyond the widest word.
    for (ball, reference) in [
        (
            one.try_exp()?,
            "2.71828182845904523536028747135266249775724709369995957496696762772407663035354759",
        ),
        (
            two.try_ln()?,
            "0.69314718055994530941723212145817656807550013436025525412068000949339362196969472",
        ),
    ] {
        let lo = T::parse_round(reference, Rounding::Floor)?.0;
        let hi = T::parse_round(reference, Rounding::Ceiling)?.0;
        assert!(lo < hi);
        assert!(ball.try_interval()?.encloses(Interval::new(lo, hi)?));
        assert_eq!(*ball.radius(), hi.try_sub(&lo)?);
    }

    // Nonzero input spread on both sides of exp(0) and ln(1).
    let x = Ball::new(T::ZERO, T::ONE)?;
    let y = Ball::new(T::ONE, T::parse_exact("0.5")?)?;
    assert!(
        x.try_exp()?
            .try_interval()?
            .encloses(x.try_interval()?.try_exp()?)
    );
    assert!(
        y.try_ln()?
            .try_interval()?
            .encloses(y.try_interval()?.try_ln()?)
    );
    for invalid in [zero, x, Ball::new(T::ONE, T::ONE)?] {
        assert_eq!(invalid.try_ln(), Err(ConversionError::Invalid));
    }

    // Saturation must not turn overflow into a finite enclosure.
    let huge = Ball::new(T::MAX, T::ZERO)?;
    assert_eq!(huge.try_exp(), Err(ConversionError::Range));
    let wide = Ball::new(T::MAX, T::MIN_POSITIVE_SUBNORMAL)?;
    assert_eq!(wide.try_ln(), Err(ConversionError::Range));
    let tiny = Ball::new(T::MIN, T::ZERO)?.try_exp()?;
    assert_eq!(tiny.into_parts(), (T::ZERO, T::MIN_POSITIVE_SUBNORMAL));
    Ok(())
}

#[test]
fn all_words() -> Test {
    check::<Bid32>()?;
    check::<Bid64>()?;
    check::<Bid96>()?;
    check::<Bid128>()?;
    check::<Bid256>()?;
    check::<Dpd32>()?;
    check::<Dpd64>()?;
    check::<Dpd96>()?;
    check::<Dpd128>()?;
    check::<Dpd256>()
}
