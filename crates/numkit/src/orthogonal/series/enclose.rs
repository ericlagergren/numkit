//! Outward evaluation on finite decimal intervals and balls.

use super::ChebyshevSeries;
use crate::{
    Ball, Context, ConversionError, Decimal, Interval, MAX_EXPONENT, Rational, Rounding::Ceiling,
    interval::directed,
};

/// Closed decimal argument or result.
type Bounds = Interval<Decimal>;

/// Bound |T″ₖ| on [−1, 1]. Since k < 2³², the product is below 2¹²⁸
/// even before exact division by three. One of k−1, k and k+1 is a
/// multiple of three. The constant polynomial has zero derivative.
const fn second_derivative_bound(k: u32) -> u128 {
    let square = (k as u128) * (k as u128);
    square * square.saturating_sub(1) / 3
}

/// Intersect two enclosures of the same nonempty set.
fn intersect(x: Bounds, y: Bounds) -> Result<Bounds, ConversionError> {
    x.intersection(y).ok_or(ConversionError::Invalid)
}

/// On [−1, 1], |Tₖ| ≤ 1 and |Uₖ₋₁| ≤ k.
fn limit(x: Bounds, magnitude: i128, unit: bool) -> Result<Bounds, ConversionError> {
    if unit {
        let bound = Decimal::from(magnitude);
        intersect(x, Bounds::new(-&bound, bound)?)
    } else {
        Ok(x)
    }
}

/// The two live basis intervals are Uₖ₋₂ and Uₖ₋₁, starting with
/// U₋₁ = 0 and U₀ = 1. Use Tₖ = x Uₖ₋₁ − Uₖ₋₂ and T′ₖ = k Uₖ₋₁.
fn recurrence<const DERIVATIVE: bool>(
    terms: &[Rational],
    constant: &Bounds,
    x: &Bounds,
    unit: bool,
    cx: &mut Context,
) -> Result<(Bounds, Bounds), ConversionError> {
    let mut value = constant.clone();
    let mut slope = Bounds::singleton(Decimal::ZERO)?;
    let mut previous = slope.clone();
    let mut current = Bounds::singleton(Decimal::ONE)?;
    // A linear polynomial never needs 2x, which could overflow.
    let twice = if terms.len() > 1 {
        x.add_with(x, cx)?
    } else {
        x.clone()
    };
    for (i, c) in terms.iter().rev().enumerate() {
        let k = (i + 1) as i128;
        let minus_previous = previous.try_neg()?;
        if c != &Rational::ZERO {
            let t = if k == 1 {
                x.clone()
            } else {
                limit(x.mul_add_with(&current, &minus_previous, cx)?, 1, unit)?
            };
            let coefficient = Bounds::from_rational(c, cx)?;
            value = coefficient.mul_add_with(&t, &value, cx)?;
            if DERIVATIVE {
                let weight = Bounds::from_rational(&(c * Rational::from_integer(k)), cx)?;
                slope = weight.mul_add_with(&current, &slope, cx)?;
            }
        }
        if i + 1 == terms.len() {
            break;
        }
        let next = twice.mul_add_with(&current, &minus_previous, cx)?;
        previous = current;
        current = limit(next, k + 1, unit)?;
    }
    Ok((value, slope))
}

/// Enlarge the point enclosure by width times a Lipschitz bound.
fn expand(
    point: &Bounds,
    width: &Decimal,
    lipschitz: &Decimal,
    cx: &mut Context,
) -> Result<Bounds, ConversionError> {
    let r = directed(cx, Ceiling, |w| w.mul(width, lipschitz))?;
    point.add_with(&Bounds::new(-&r, r)?, cx)
}

/// Narrow intervals can lose most of their precision to repeated
/// occurrences of x. Intersect with independent mean-value bounds
/// about one endpoint when the width is below one.
fn enclose<const DERIVATIVE: bool>(
    coefficients: &[Rational],
    input: impl FnOnce(&mut Context) -> Result<Bounds, ConversionError>,
    cx: &mut Context,
) -> Result<(Bounds, Bounds), ConversionError> {
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let Some((c, terms)) = coefficients.split_last() else {
        return Ok((zero.clone(), zero));
    };
    let constant = Bounds::from_rational(c, cx)?;
    let Some(first) = terms.iter().position(|c| c != &Rational::ZERO) else {
        return Ok((constant, zero));
    };
    let (_, terms) = terms.split_at(first);
    let x = input(cx)?;
    let (lo, hi) = x.as_bounds();
    let unit = lo >= &-Decimal::ONE && hi <= &Decimal::ONE;
    let (value, slope) = recurrence::<DERIVATIVE>(terms, &constant, &x, unit, cx)?;
    if !unit || x.is_singleton() || terms.len() == 1 {
        return Ok((value, slope));
    }
    let width = x.width_with(cx)?;
    if width >= Decimal::ONE {
        return Ok((value, slope));
    }
    // Prefer the endpoint nearer ±1 where the global caps can
    // also eliminate part of the symmetric Lipschitz enclosure.
    let anchor = if -lo > *hi { lo } else { hi };
    let point = Bounds::singleton(anchor.clone())?;
    let (f, df) = recurrence::<DERIVATIVE>(terms, &constant, &point, true, cx)?;
    let mut first = Decimal::ZERO;
    let mut second = Decimal::ZERO;
    for (i, c) in terms.iter().rev().enumerate() {
        if c == &Rational::ZERO {
            continue;
        }
        // |T′ₖ| ≤ k². Write Uₖ₋₁ as the sum of T_{|k−1−2r|}
        // for 0 ≤ r < k. Then |T″ₖ| ≤ k ∑ (k−1−2r)² = k²(k²−1)/3.
        // The constructor guarantees that every degree fits u32.
        let k = u32::try_from(i + 1).map_err(|_| ConversionError::Range)?;
        let magnitude = if c.is_sign_negative() { -c } else { c.clone() };
        let bound = directed(cx, Ceiling, |w| magnitude.to_decimal(w))?;
        first = directed(cx, Ceiling, |w| {
            w.fma(&bound, &Decimal::from(u64::from(k).pow(2)), &first)
        })?;
        if DERIVATIVE && k > 1 {
            let factor = Decimal::from(second_derivative_bound(k));
            second = directed(cx, Ceiling, |w| w.fma(&bound, &factor, &second))?;
        }
    }
    let value = intersect(value, expand(&f, &width, &first, cx)?)?;
    let slope = if DERIVATIVE {
        intersect(slope, expand(&df, &width, &second, cx)?)?
    } else {
        slope
    };
    Ok((value, slope))
}

impl ChebyshevSeries<'_> {
    /// Keep caller options, including exact arithmetic. Use the library
    /// exponent range and up to 72 guard digits before the final rounding.
    fn evaluate_bounds<const DERIVATIVE: bool>(
        &self,
        input: impl FnOnce(&mut Context) -> Result<Bounds, ConversionError>,
        cx: &mut Context,
    ) -> Result<(Bounds, Bounds), ConversionError> {
        let degree = self.coefficients().len().saturating_sub(1);
        let guard = 8 + degree.div_ceil(2).min(64);
        let mut work = Context {
            p: cx.p + guard.min(Context::MAX_PRECISION.saturating_sub(cx.p)),
            emin: -MAX_EXPONENT,
            emax: MAX_EXPONENT,
            clamp: false,
            ..*cx
        };
        work.clear_status();
        let result = enclose::<DERIVATIVE>(self.coefficients(), input, &mut work);
        cx.raise(work.status());
        let (value, slope) = result?;
        let value = value.round_with(cx)?;
        Ok((
            value,
            if DERIVATIVE {
                slope.round_with(cx)?
            } else {
                slope
            },
        ))
    }

    /// Enclose every value on a finite interval by directed recurrence.
    /// The bounds can overestimate the range. On [−1, 1] the basis
    /// bounds and a mean-value estimate for short intervals reduce
    /// the effect of repeated occurrences of the input.
    ///
    /// Uses up to 72 extra digits, capped by [`Context::MAX_PRECISION`], and the
    /// library exponent range internally. The caller's limits apply to
    /// the returned bounds. Conditions accumulate in the caller without
    /// changing its rounding mode or traps.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval, Rational as Q, orthogonal::ChebyshevSeries};
    /// let c = [Q::new(1, 2)?, Q::ZERO, Q::new(1, 2)?]; // x²
    /// let series = ChebyshevSeries::new(&c)?;
    /// let x = Interval::new(-Decimal::ONE, Decimal::ONE)?;
    /// let y = series.evaluate_interval_with(&x, &mut Context::new(8)?)?;
    /// assert_eq!(y, Interval::new(Decimal::ZERO, Decimal::ONE)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`ConversionError::Range`] reports overflow or excessive work.
    /// An exact context rejects nonterminating decimal coefficients
    /// with [`ConversionError::Invalid`].
    pub fn evaluate_interval_with(
        &self,
        x: &Interval<Decimal>,
        cx: &mut Context,
    ) -> Result<Interval<Decimal>, ConversionError> {
        self.evaluate_bounds::<false>(|_| Ok(x.clone()), cx)
            .map(|v| v.0)
    }

    /// Enclose the value and first derivative throughout a finite
    /// interval. Both enclosures use the same basis recurrence.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::evaluate_interval_with`] apply to both results.
    pub fn evaluate_interval_with_derivative(
        &self,
        x: &Interval<Decimal>,
        cx: &mut Context,
    ) -> Result<(Interval<Decimal>, Interval<Decimal>), ConversionError> {
        self.evaluate_bounds::<true>(|_| Ok(x.clone()), cx)
    }

    /// Enclose the value on a decimal ball. The output radius
    /// includes rounding of the new center.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Self::evaluate_interval_with`],
    /// [`Ball::interval_with`] and [`Ball::from_interval_with`].
    pub fn evaluate_ball_with(
        &self,
        x: &Ball<Decimal>,
        cx: &mut Context,
    ) -> Result<Ball<Decimal>, ConversionError> {
        let (value, _) = self.evaluate_bounds::<false>(|w| x.interval_with(w), cx)?;
        Ball::from_interval_with(value, cx)
    }

    /// Enclose the value and first derivative throughout a decimal
    /// ball, including rounding of both new centers.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::evaluate_ball_with`] apply to both results.
    pub fn evaluate_ball_with_derivative(
        &self,
        x: &Ball<Decimal>,
        cx: &mut Context,
    ) -> Result<(Ball<Decimal>, Ball<Decimal>), ConversionError> {
        let (value, slope) = self.evaluate_bounds::<true>(|w| x.interval_with(w), cx)?;
        Ok((
            Ball::from_interval_with(value, cx)?,
            Ball::from_interval_with(slope, cx)?,
        ))
    }
}

/// Regression for the dependence on repeated occurrences of the input.
/// The public mean-value intersection is checked in chebyshev_interval.
#[cfg(test)]
#[test]
fn before_mean_value_intersection() -> Result<(), ConversionError> {
    let mut terms = alloc::vec![Rational::ONE];
    terms.resize(64, Rational::ZERO);
    let x = Bounds::new(Decimal::new(99999, 5), Decimal::ONE)?;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let mut cx = Context::new(46).map_err(|_| ConversionError::Invalid)?;
    let (value, slope) = recurrence::<true>(&terms, &zero, &x, true, &mut cx)?;
    assert_eq!(value, Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    assert_eq!(
        slope,
        Bounds::new(Decimal::from(-4096), Decimal::from(4096))?
    );
    Ok(())
}

/// The undivided product exceeds i128::MAX at the largest degree.
#[cfg(test)]
#[test]
fn full_degree_second_derivative() {
    assert_eq!(second_derivative_bound(0), 0);
    assert_eq!(second_derivative_bound(1), 0);
    assert_eq!(second_derivative_bound(2), 4);
    assert_eq!(second_derivative_bound(3), 24);
    assert_eq!(
        second_derivative_bound(u32::MAX),
        113_427_455_534_675_271_166_183_659_139_183_411_200
    );
}

#[cfg(test)]
#[test]
fn chebyshev_guards_above_the_legacy_precision() -> Result<(), ConversionError> {
    let coefficients = [Rational::ONE, Rational::ZERO];
    let series = ChebyshevSeries::new(&coefficients)?;
    let p = crate::MAX_PRECISION + 1;
    let mut cx = Context::new(p).map_err(|_| ConversionError::Invalid)?;
    let (value, _) = series.evaluate_bounds::<false>(
        |work| {
            assert_eq!(work.precision(), p + 9);
            Bounds::singleton(Decimal::ONE)
        },
        &mut cx,
    )?;
    assert_eq!(value, Bounds::singleton(Decimal::ONE)?);
    Ok(())
}
