//! Uniform open disks containing every complex polynomial root.
use super::{Coefficient, ComplexBallPolynomial, RealError, context};
use crate::{Ball, Complex, Context, ConversionError, Decimal, MAX_EXPONENT, real::Bounds};

impl ComplexBallPolynomial {
    /// Bound the distance of every root from the given exact center.
    ///
    /// For `Some(r)` every allowed polynomial has degree equal to the
    /// normalized coefficient count minus one. All its roots lie strictly
    /// inside the disk of radius r. A nonzero constant and a polynomial
    /// with all lower translated coefficients zero receive radius one.
    ///
    /// Returns `None` for the zero polynomial or when a positive lower
    /// bound on the leading modulus cannot be certified. This includes
    /// every leading coefficient box containing zero.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let tiny = Complex::new(Ball::new(Decimal::new(1, 90), Decimal::ZERO)?, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[one, Complex::new(zero.clone(), zero), tiny])?;
    /// let center = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let r = f.root_radius_at(&center, 16)?.ok_or(RealError::Unresolved)?;
    /// assert!(r > Decimal::new(1, 45) && r < Decimal::new(1, 42));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for precision outside 1 through 4096
    /// digits and [`RealError::Domain`] for a nonfinite center.
    /// Arithmetic errors propagate if translation or component bounds
    /// fail, or neither radius bound fits the working range.
    pub fn root_radius_at(
        &self,
        center: &Complex<Decimal>,
        precision: usize,
    ) -> Result<Option<Decimal>, RealError> {
        let mut out = context(precision, 0)?;
        if !center.re.is_finite() || !center.im.is_finite() {
            return Err(RealError::Domain);
        }
        let Some(leading) = self.coefficients.first() else {
            return Ok(None);
        };
        if leading.contains_zero() {
            return Ok(None);
        }
        if self.degree_bound() == 0 {
            return Ok(Some(Decimal::ONE));
        }

        // Translation preserves the leading coefficient. Obtain its
        // lower bound from the original box before translating.
        let digits = (precision + 24).min(4096);
        let mut work = context(digits, 0)?;
        let x = near(&leading.re, &mut work)?;
        let y = near(&leading.im, &mut work)?;
        let lower = if x > y { x } else { y };
        if lower.is_zero() {
            return Ok(None);
        }

        let shifted;
        let p = if center.re.is_zero() && center.im.is_zero() {
            self
        } else {
            let c = Coefficient::new(
                Ball::new(center.re.clone(), Decimal::ZERO)?,
                Ball::new(center.im.clone(), Decimal::ZERO)?,
            );
            shifted = self.taylor_shift_at(&c, digits)?;
            &shifted
        };
        Ok(Some(radius(p, &lower, &mut work, &mut out)?))
    }
}

/// Least absolute value in `x`, rounded down.
fn near(x: &Ball<Decimal>, cx: &mut Context) -> Result<Decimal, ConversionError> {
    if x.is_singleton() {
        return Ok(x.center().abs());
    }
    let (lo, hi) = x.interval_with(cx)?.into_bounds();
    Ok(if lo > Decimal::ZERO {
        lo
    } else if hi < Decimal::ZERO {
        -hi
    } else {
        Decimal::ZERO
    })
}

/// Greatest absolute value in `x`, rounded up.
fn far(x: &Ball<Decimal>, cx: &mut Context) -> Result<Decimal, ConversionError> {
    if x.is_singleton() {
        return Ok(x.center().abs());
    }
    let (lo, hi) = x.interval_with(cx)?.into_bounds();
    Ok(if lo.total_cmp_abs(&hi).is_gt() {
        lo.abs()
    } else {
        hi.abs()
    })
}

/// A radius containing every root, given a positive `lower` bound on the
/// largest component of the leading coefficient.
fn radius(
    p: &ComplexBallPolynomial,
    lower: &Decimal,
    work: &mut Context,
    out: &mut Context,
) -> Result<Decimal, ConversionError> {
    let mut max = Decimal::ZERO;
    let mut mixed = false;
    let mut exponent = i128::MIN;
    for (gap, c) in p.coefficients.iter().enumerate().skip(1) {
        let x = far(&c.re, work)?;
        let y = far(&c.im, work)?;
        mixed |= !x.is_zero() && !y.is_zero();
        let upper = if x > y { x } else { y };
        if upper.is_zero() {
            continue;
        }
        // Compute ceil((adj(upper) + 1 − adj(lower))/gap) with
        // signed exponents. No quotient of magnitudes is required.
        let order = i128::from(upper.adjusted()) + 1 - i128::from(lower.adjusted());
        exponent = exponent.max(-(-order).div_euclid(gap as i128));
        if upper > max {
            max = upper;
        }
    }
    if max.is_zero() {
        return Ok(Decimal::ONE);
    }

    // A component bound costs a factor sqrt(2) for a mixed term.
    // The respective geometric sums are < 1 and ≤ sqrt(2)/2.
    let scaled = if exponent > i128::from(MAX_EXPONENT) {
        None
    } else {
        let e = exponent.max(i128::from(out.etiny())) as i64;
        let factor = if mixed { 3_u32 } else { 2_u32 };
        let r = Decimal::from_parts(false, factor.into(), e)?;
        if e < 0 {
            return Ok(r);
        }
        Some(r)
    };
    match cauchy(max, lower, mixed, out) {
        Ok(r) => Ok(match scaled {
            Some(s) if s < r => s,
            _ => r,
        }),
        Err(ConversionError::Range) => scaled.ok_or(ConversionError::Range),
        Err(e) => Err(e),
    }
}

/// Cauchy's bound 1 + max/`lower`, doubling the ratio for mixed components.
fn cauchy(
    max: Decimal,
    lower: &Decimal,
    mixed: bool,
    cx: &mut Context,
) -> Result<Decimal, ConversionError> {
    let lead = Bounds::singleton(lower.clone())?;
    let mut ratio = Bounds::singleton(max)?.div_with(&lead, cx)?;
    if mixed {
        ratio = ratio.add_with(&ratio, cx)?;
    }
    let one = Bounds::singleton(Decimal::ONE)?;
    Ok(ratio.add_with(&one, cx)?.into_bounds().1)
}
