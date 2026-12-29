//! Univariate range bounds and exact rational witnesses.

use numkit::{
    Ball, Context, ConversionError, Decimal, MAX_EXPONENT, Rational, binary,
    real::{BinarySet, Bounds, DecimalSet as RealSet, RealError, SetImage},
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
    assert!(x.polynomial_at(&zeros, 8, 5).is_ok());
    let mut high = vec![point(0)?; 66];
    high[0] = point(1)?;
    assert_eq!(
        x.polynomial_at(&high, 4097, 1)?,
        SetImage::Defined(Bounds::new(-Decimal::ONE, Decimal::ONE)?)
    );
    assert_eq!(
        x.polynomial_derivative_at(&high, 8, 17),
        Err(RealError::Limit)
    );
    assert_eq!(x.polynomial_at(&[], 0, 0), Err(RealError::Limit));
    assert_eq!(
        x.polynomial_at(&[], Context::MAX_PRECISION + 1, 0),
        Err(RealError::Limit)
    );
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

#[test]
fn binary_and_decimal_bernstein_subdivision_at_order_17_and_4097() -> Result {
    // Degree 18 polynomial (x - 1/2)^18 = (x^2 - x + 1/4)^9 has minimum 0 at the
    // subdivision midpoint x = 1/2 of [0, 1].
    let one = Decimal::ONE;
    let half = Decimal::new(5, 1);
    let mut coeffs = vec![Decimal::ZERO; 19];
    let mut binom = 1i64;
    let mut neg_half_pow = Decimal::ONE;
    for (j, slot) in coeffs.iter_mut().enumerate() {
        *slot = Decimal::from(binom) * &neg_half_pow;
        if j < 18 {
            binom = binom * (18 - j as i64) / (j as i64 + 1);
            neg_half_pow = &neg_half_pow * &-&half;
        }
    }
    let ball_coeffs: Vec<Ball<Decimal>> = coeffs
        .iter()
        .map(|c| Ball::new(c.clone(), Decimal::ZERO))
        .collect::<core::result::Result<_, _>>()?;
    let unit = RealSet::from(Bounds::new(Decimal::ZERO, one)?);
    let range = defined(unit.polynomial_at(&ball_coeffs, 4097, 1)?)?;
    // Exact range on [0, 1] is [0, 2^-18] ≈ [0, 3.8147e-6].
    let upper_bound = Decimal::new(4, 6);
    let tiny = Decimal::new(1, 100);
    assert!(range.contains(Decimal::ZERO));
    assert!(range.as_bounds().0 >= &-tiny && range.as_bounds().1 <= &upper_bound);

    // Same polynomial at 4,097-bit binary precision with depth 1.
    let bin_coeffs: Vec<Ball<binary::Float>> = coeffs
        .iter()
        .map(|c| Ball::new(c.to_rational()?.to_binary_exact()?, binary::Float::ZERO))
        .collect::<core::result::Result<_, _>>()?;
    let bin_unit = BinarySet::from(Bounds::new(binary::Float::ZERO, binary::Float::ONE)?);
    let SetImage::Defined(bin_range) = bin_unit.polynomial_at(&bin_coeffs, 4097, 1)? else {
        return Err("expected defined binary range".into());
    };
    let bin_upper = Rational::new(1, 1 << 17)?.to_binary_exact()?;
    let bin_tiny = Rational::new(1, 1 << 100)?.to_binary_exact()?;
    assert!(bin_range.contains(binary::Float::ZERO));
    assert!(bin_range.as_bounds().0 >= &-bin_tiny && bin_range.as_bounds().1 <= &bin_upper);
    Ok(())
}
