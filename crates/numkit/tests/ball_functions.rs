//! Check that recentering covers both directed endpoints, including midpoint error.

use core::fmt::Debug;

use numkit::{
    Ball, Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalHyperbolicRound,
    DecimalInspect, DecimalMean, DecimalTrigRound, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Interval,
    IntervalEndpoint, Rounding,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn check<T>() -> Test
where
    T: IntervalEndpoint
        + DecimalMean
        + DecimalTrigRound
        + DecimalHyperbolicRound
        + DecimalInspect
        + Debug,
{
    let zero = Ball::new(T::ZERO, T::ZERO)?;
    let one = Ball::new(T::ONE, T::ZERO)?;
    let unit = Ball::new(T::ZERO, T::ONE)?;
    let half = T::parse_exact("0.5")?;
    let arc = Ball::new(T::parse_exact("1.5")?, half)?;
    for x in [arc, -arc] {
        let i = x.try_interval()?.try_sin()?;
        let sin = x.try_sin()?;
        assert!(sin.contains(&i.lower()) && sin.contains(&i.upper()));
        assert!(x.try_cos()?.contains(&T::ZERO));
        assert_eq!(x.try_tan(), Err(ConversionError::Invalid));
    }
    assert!(arc.try_sin()?.contains(&T::ONE));
    assert!((-arc).try_sin()?.contains(&T::ONE.try_neg()?));
    assert!(unit.try_cos()?.contains(&T::ONE));
    let full = Ball::new(T::ZERO, T::parse_exact("4")?)?;
    assert_eq!(full.try_sin()?, unit);
    assert_eq!(full.try_cos()?, unit);
    assert_eq!(full.try_tan(), Err(ConversionError::Invalid));

    // Reference digits from mpmath at 90 decimal places, rounded to 80.
    // Each value at one lies strictly between adjacent words. A midpoint
    // rounded to either one of them must include a full ulp in its radius.
    for (ball, digits) in [
        (
            one.try_sin()?,
            "0.84147098480789650665250232163029899962256306079837106567275170999191040439123967",
        ),
        (
            one.try_cos()?,
            "0.54030230586813971740093660744297660373231042061792222767009725538110039477447176",
        ),
        (
            one.try_tan()?,
            "1.55740772465490223050697480745836017308725077238152003838394660569886139715172729",
        ),
    ] {
        let lo = T::parse_round(digits, Rounding::Floor)?.0;
        let hi = T::parse_round(digits, Rounding::Ceiling)?.0;
        assert!(ball.contains(&lo) && ball.contains(&hi));
        assert_eq!(*ball.radius(), hi.try_sub(&lo)?);
    }

    // Reuse the independent directed MPFR bounds for the original rectangles.
    let from_bounds =
        |a, b| Ball::try_from_interval(Interval::new(T::parse_exact(a)?, T::parse_exact(b)?)?);
    for line in include_str!("interval_inverse.txt").lines() {
        let mut row = line.split_whitespace();
        let [
            Some(op),
            Some(a),
            Some(b),
            Some(c),
            Some(d),
            Some(lo),
            Some(hi),
            None,
        ] = [(); 8].map(|_| row.next())
        else {
            return Err(line.into());
        };
        let y = from_bounds(a, b)?;
        let ball = match op {
            "asin" => y.try_asin(),
            "acos" => y.try_acos(),
            "atan" => y.try_atan(),
            "atan2" => y.try_atan2(from_bounds(c, d)?),
            "sinh" => y.try_sinh(),
            "cosh" => y.try_cosh(),
            "tanh" => y.try_tanh(),
            "asinh" => y.try_asinh(),
            "acosh" => y.try_acosh(),
            "atanh" => y.try_atanh(),
            _ => return Err(line.into()),
        }?;
        assert!(
            ball.contains(&T::parse_round(lo, Rounding::Floor)?.0),
            "{line}"
        );
        assert!(
            ball.contains(&T::parse_round(hi, Rounding::Ceiling)?.0),
            "{line}"
        );
    }

    // A zero radius retains the center's branch, even if the radius is -0.
    for radius in [T::ZERO, T::ZERO.try_neg()?] {
        let y = Ball::new(T::ZERO, radius)?;
        let upper = y.try_atan2(-one)?;
        assert!(upper.try_interval()?.lower() > T::ZERO);
        assert_eq!((-y).try_atan2(-one)?, -upper);
    }
    let cut = unit.try_atan2(-one)?;
    assert_eq!(cut.center(), &T::ZERO);
    assert!(cut.contains(&T::ZERO.atan2_round(T::ONE.try_neg()?, Rounding::Ceiling).0));
    assert_eq!(unit.try_atan2(unit), Err(ConversionError::Invalid));
    assert_eq!(zero.try_atan2(zero), Err(ConversionError::Invalid));

    let outside = Ball::new(T::ONE, half)?;
    for x in [outside, -outside] {
        assert_eq!(x.try_asin(), Err(ConversionError::Invalid));
        assert_eq!(x.try_acos(), Err(ConversionError::Invalid));
    }
    assert_eq!(outside.try_acosh(), Err(ConversionError::Invalid));
    assert_eq!(unit.try_atanh(), Err(ConversionError::Invalid));
    let huge = Ball::new(T::MAX, T::ZERO)?;
    assert_eq!(huge.try_sinh(), Err(ConversionError::Range));
    assert_eq!(huge.try_cosh(), Err(ConversionError::Range));
    let tiny = T::MIN_POSITIVE_SUBNORMAL;
    assert_eq!(
        Ball::new(T::MAX, tiny)?.try_sin(),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Ball::new(tiny, T::ZERO)?.try_tanh()?.into_parts(),
        (T::ZERO, tiny)
    );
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
