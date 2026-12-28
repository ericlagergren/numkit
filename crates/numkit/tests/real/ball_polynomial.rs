//! Univariate range bounds and exact rational witnesses.

use numkit::{
    Ball, Context, ConversionError, Decimal, MAX_EXPONENT, Rational,
    real::{Bounds, DecimalSet as RealSet, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(n: i32) -> Result<Ball<Decimal>> {
    Ok(Ball::new(Decimal::from(n), Decimal::ZERO)?)
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("unexpected image {other:?}").into()),
    }
}

#[test]
fn repeated_variable_and_stationary_point() -> Result {
    let domain = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    let coefficients = [point(-1)?, point(1)?, point(0)?];
    let mut cx = Context::new(8)?;
    let mut horner = Bounds::singleton(Decimal::ZERO)?;
    for c in &coefficients {
        horner = horner.mul_add_with(&domain, &c.interval_with(&mut cx)?, &mut cx)?;
    }
    assert_eq!(horner, domain);
    let half = Decimal::new(5, 1);
    let ball = Ball::new(half.clone(), half.clone())?;
    for x in [RealSet::from(domain), RealSet::from(ball)] {
        let coarse = defined(x.polynomial_at(&coefficients, 8, 0)?)?;
        assert_eq!(coarse, Bounds::new(Decimal::ZERO, half.clone())?);
        for depth in [1, 2, 10] {
            let refined = defined(x.polynomial_at(&coefficients, 8, depth)?)?;
            assert_eq!(refined, Bounds::new(Decimal::ZERO, Decimal::new(25, 2))?);
            let derivative = defined(x.polynomial_derivative_at(&coefficients, 8, depth)?)?;
            assert_eq!(derivative, Bounds::new(-Decimal::ONE, Decimal::ONE)?);
        }
    }
    Ok(())
}

fn contains(interval: &Bounds, r: &Rational) -> Result {
    let (a, b) = interval.as_bounds();
    assert!(
        a.to_rational()? <= *r && *r <= b.to_rational()?,
        "{interval} missed {r}"
    );
    Ok(())
}

#[test]
fn exact_cubic_values_and_derivatives_for_all_coefficient_corners() -> Result {
    // Coefficients are in thousandths. The quadratic coefficient spans zero.
    let raw = [(1250, 20), (0, 750), (-3142, 50), (2500, 1)];
    let c = raw
        .iter()
        .map(|&(center, radius)| Ball::new(Decimal::new(center, 3), Decimal::new(radius, 3)))
        .collect::<core::result::Result<Vec<_>, _>>()?;
    // [-7/4, 5/4] includes both signs and is inexact at one digit.
    let args = [
        RealSet::from(Bounds::new(Decimal::new(-175, 2), Decimal::new(125, 2))?),
        RealSet::from(Ball::new(Decimal::new(-25, 2), Decimal::new(15, 1))?),
    ];
    let mut samples = Vec::new();
    for choice in 0..16 {
        for step in 0..=13 {
            let x = Rational::new(-7 * 13 + 12 * step, 4 * 13)?;
            let mut y = Rational::ZERO;
            let mut dy = Rational::ZERO;
            for (i, (center, radius)) in raw.into_iter().enumerate() {
                let offset = if choice & (1 << i) == 0 {
                    -radius
                } else {
                    radius
                };
                let coefficient = Rational::new(center + offset, 1000)?;
                dy = &dy * &x + &y;
                y = &y * &x + coefficient;
            }
            samples.push((y, dy));
        }
    }
    for x in args {
        for p in [1, 4, 19] {
            let mut previous: Option<(Bounds, Bounds)> = None;
            for depth in [0, 1, 2, 4] {
                let value = defined(x.polynomial_at(&c, p, depth)?)?;
                let derivative = defined(x.polynomial_derivative_at(&c, p, depth)?)?;
                for (y, dy) in &samples {
                    contains(&value, y)?;
                    contains(&derivative, dy)?;
                }
                if let Some((v, d)) = previous {
                    assert!(v.encloses(value.clone()));
                    assert!(d.encloses(derivative.clone()));
                }
                previous = Some((value, derivative));
            }
        }
    }
    Ok(())
}

#[test]
fn empty_constant_zero_and_singleton_inputs() -> Result {
    let x = RealSet::from(Bounds::singleton(Decimal::from(2))?);
    let zero = SetImage::Defined(Bounds::singleton(Decimal::ZERO)?);
    for c in [vec![], vec![point(0)?, point(0)?]] {
        assert_eq!(x.polynomial_at(&c, 10, 1)?, zero);
        assert_eq!(x.polynomial_derivative_at(&c, 10, 1)?, zero);
    }
    let constant = Ball::new(Decimal::ONE, Decimal::new(25, 2))?;
    assert_eq!(
        x.polynomial_at(core::slice::from_ref(&constant), 3, 0)?,
        SetImage::Defined(Bounds::new(Decimal::new(75, 2), Decimal::new(125, 2))?)
    );
    assert_eq!(x.polynomial_derivative_at(&[constant], 3, 0)?, zero);
    let c = [point(0)?, point(2)?, point(-3)?, point(5)?];
    assert_eq!(
        x.polynomial_at(&c, 10, 1)?,
        SetImage::Defined(Bounds::singleton(Decimal::from(7))?)
    );
    assert_eq!(
        x.polynomial_derivative_at(&c, 10, 1)?,
        SetImage::Defined(Bounds::singleton(Decimal::from(5))?)
    );
    assert_eq!(RealSet::Empty.polynomial_at(&c, 10, 1)?, SetImage::Empty);
    assert_eq!(
        RealSet::Empty.polynomial_derivative_at(&c, 10, 1)?,
        SetImage::Empty
    );
    Ok(())
}

#[test]
fn degree_work_and_arithmetic_limits() -> Result {
    let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    let zeros = vec![point(0)?; 65];
    assert!(x.polynomial_at(&zeros, 8, 4).is_ok());
    assert_eq!(x.polynomial_at(&zeros, 8, 5), Err(RealError::Limit));
    assert_eq!(
        x.polynomial_derivative_at(&zeros, 8, 5),
        Err(RealError::Limit)
    );
    assert_eq!(
        x.polynomial_at(&vec![point(1)?; 66], 8, 0),
        Err(RealError::Limit)
    );
    assert_eq!(x.polynomial_at(&[], 0, 0), Err(RealError::Limit));
    assert_eq!(x.polynomial_at(&[], 2, u32::MAX), Err(RealError::Limit));
    let huge = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let wide = RealSet::from(Bounds::new(Decimal::ONE, huge)?);
    let square = [point(1)?, point(0)?, point(0)?];
    assert_eq!(
        wide.polynomial_at(&square, 8, 1),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}
