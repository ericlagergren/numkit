//! Binary enclosures, native precision and certificates.
use core::cmp::Ordering;

use numkit::{
    BigUint, ConversionError, Decimal, Fixed64, MAX_EXPONENT, QuadraticSurd, Rational, Rounding,
    binary::{Context, Float},
    real::{Accuracy, BinaryReal, Bounds, ComputableReal, Real, RealEndpoint, RealError},
};

use super::Probe;

type Test = Result<(), Box<dyn std::error::Error>>;

fn power(exponent: i64) -> Result<Float, ConversionError> {
    Float::from_parts(false, BigUint::ONE, exponent)
}

#[test]
fn native_endpoints_and_width() -> Test {
    let root = Real::<Float>::from(2).sqrt();
    let source: &dyn ComputableReal<Float> = &root;
    let bounds: Bounds<Float> = source.enclose(3)?;
    assert_eq!(bounds, Bounds::new(Float::from(1.375), Float::from(1.5))?);
    let fine = root.enclose(256)?;
    let (lo, hi) = fine.as_bounds();
    assert!(lo * lo < Float::from(2) && hi * hi > Float::from(2));
    assert!(hi - lo <= power(-256)?);
    let surd = QuadraticSurd::sqrt(Rational::from_integer(2))?;
    assert_eq!(BinaryReal::from(surd).enclose(256)?, fine);
    assert!((&root * &root).enclose(90)?.contains(Float::from(2)));

    // Neither a decimal expansion nor an expanded rational fits this exponent.
    let huge = power(MAX_EXPONENT - 1)?;
    assert_eq!(huge.to_decimal_exact(), Err(ConversionError::Range));
    let exact = BinaryReal::try_from(huge.clone())?;
    assert_eq!(exact.enclose(1)?, Bounds::singleton(huge)?);
    assert_eq!(
        (&exact / &exact).enclose(1)?,
        Bounds::singleton(Float::ONE)?
    );
    assert!(BinaryReal::try_from(Float::INFINITY).is_err());
    assert!(BinaryReal::try_from(Float::NAN).is_err());
    Ok(())
}

#[test]
fn exact_inputs_and_rounding() -> Test {
    let tenth = BinaryReal::try_from(Decimal::new(1, 1))?;
    let ratio = Rational::new(1, 10)?;
    let bounds = tenth.enclose(110)?;
    let (lo, hi) = bounds.as_bounds();
    assert!(lo.to_rational()? < ratio && hi.to_rational()? > ratio);
    assert_eq!(BinaryReal::from(ratio.clone()).enclose(110)?, bounds);
    for mode in [Rounding::HalfEven, Rounding::Ceiling, Rounding::Floor] {
        let target = Context::new(80)?.with_rounding(mode);
        let proof = tenth.round_with(&target)?;
        assert_eq!(proof, {
            let mut expected = target;
            ratio.to_binary(&mut expected)
        });
        assert_eq!(tenth.enclose(110)?.try_round_in(&target)?, Some(proof));
        assert!(target.status().is_empty());
    }
    let cents = tenth.round_to::<Fixed64<2>>(Rounding::HalfEven)?;
    assert_eq!(cents.raw(), 10);
    let zero = BinaryReal::try_from(-Decimal::ZERO)?;
    assert!(!zero.round_with(&Context::DEFAULT)?.is_sign_negative());
    assert_eq!(zero.sign()?, Ordering::Equal);
    Ok(())
}

#[test]
fn shared_expression_and_binary_decisions() -> Test {
    fn expression<T: RealEndpoint>() -> Real<T> {
        let one = Real::<T>::from(1);
        (&one / Real::from(3)).atan() + Real::pi() + one.exp().ln()
    }
    let binary = expression::<Float>();
    let decimal = expression::<Decimal>().enclose(55)?;
    let bounds = binary.enclose(160)?;
    let (a, b) = bounds.as_bounds();
    let (l, h) = decimal.as_bounds();
    assert!(a.to_rational()? <= h.to_rational()? && b.to_rational()? >= l.to_rational()?);
    assert!(b - a <= power(-160)?);
    assert_eq!(binary.compare(&binary)?, Ordering::Equal);
    assert_eq!(binary.compare(&BinaryReal::from(4))?, Ordering::Greater);
    let gap = BinaryReal::try_from(power(128)?)?;
    let x = (&gap + BinaryReal::from(1)) - &gap;
    assert_eq!(x.at_width(1, 128), Err(RealError::Unresolved));
    assert_eq!(x.at_width(1, 129)?, Bounds::singleton(Float::ONE)?);
    let mut e = x.evaluator();
    e.refine_with(&Context::new(64)?)?;
    assert_eq!(e.try_sign()?, None);
    Ok(())
}

#[test]
fn adaptive_limits_and_domains() -> Test {
    let pi = BinaryReal::pi();
    let goal = Accuracy::relative(power(-100)?);
    let bounds = pi.at_accuracy(goal, 160)?;
    let (l, h) = bounds.as_bounds();
    assert!(h - l <= l * &power(-100)?);
    let mut e = BinaryReal::e().evaluator();
    e.step()?;
    assert!(e.progress().reductions > 0);
    assert_eq!(
        BinaryReal::from(-1).sqrt().enclose(8),
        Err(RealError::Domain)
    );
    assert_eq!(BinaryReal::from(0).ln().enclose(8), Err(RealError::Domain));
    assert_eq!(pi.at_width(10, 9), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn elementary_and_probability_enclosures() -> Test {
    fn functions<T: RealEndpoint>() -> [Real<T>; 19] {
        let half = || Real::<T>::from(1) / Real::from(2);
        [
            half().exp_m1(),
            half().ln_1p(),
            half().asinh(),
            Real::from(2).acosh(),
            half().atanh(),
            half().sin(),
            half().cos(),
            half().tan(),
            half().asin(),
            half().acos(),
            half().atan2(Real::from(-2)),
            half().sinh(),
            half().cosh(),
            half().tanh(),
            half().erf(),
            half().erfc(),
            half().normal_cdf(),
            half().normal_sf(),
            Real::from(12).normal_sf(),
        ]
    }
    for (binary, decimal) in functions::<Float>().into_iter().zip(functions::<Decimal>()) {
        let b = binary.at_accuracy(Accuracy::relative(power(-65)?), 256)?;
        let d = decimal.at_accuracy(Accuracy::relative(Decimal::new(1, 25)), 96)?;
        let (l, h) = b.as_bounds();
        let (a, z) = d.as_bounds();
        assert!(l.to_rational()? <= z.to_rational()? && h.to_rational()? >= a.to_rational()?);
    }
    let p = BinaryReal::from(Rational::new(3, 4)?);
    let q = p.clone().normal_inv().enclose(50)?;
    let (a, b) = q.as_bounds();
    assert!(a > &Float::from(0.67) && b < &Float::from(0.68));
    assert_eq!(p.normal_isf().enclose(50)?, q.try_neg()?);
    Ok(())
}
