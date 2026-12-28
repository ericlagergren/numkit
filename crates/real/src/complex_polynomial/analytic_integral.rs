//! Enclose exponential integrals on finite complex segments.
use numkit::{Ball, Complex, Context, ConversionError, Decimal};

use super::{Coefficient, ComplexBallPolynomial, RealError, context, real};
use crate::Bounds;

impl ComplexBallPolynomial {
    /// Enclose the integral of exp(P(z)) dz along the oriented straight
    /// segment between two exact decimal points, with P equal to `self`.
    ///
    /// Center the Taylor series at the segment midpoint and keep terms
    /// through degree `order`. A [uniform analytic remainder](Self::truncated_exp_on)
    /// bounds all omitted terms. Coefficient choices remain fixed over
    /// the segment. Equal endpoints give zero.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit_real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[one, Complex::new(zero.clone(), zero)])?;
    /// let a = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let b = Complex::new(Decimal::ONE, Decimal::ZERO);
    /// // Integral of exp(z) from zero to one is e − 1.
    /// let value = f.integral_exp_between(&a, &b, 12, 16)?;
    /// assert!(value.re.center() > &Decimal::ONE);
    /// assert!(value.im.contains(&Decimal::ZERO));
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for nonfinite coordinates and
    /// [`RealError::Limit`] for order above 64 or precision outside
    /// 1 through 4096 digits. Composition, exponential certification
    /// and intermediate arithmetic limits propagate.
    pub fn integral_exp_between(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
    ) -> Result<Coefficient, RealError> {
        let mut out = context(precision, order)?;
        for z in [from, to] {
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err(RealError::Domain);
            }
        }
        if from == to {
            return Ok(real(Decimal::ZERO)?);
        }
        let digits = (precision + 24).min(4096);
        let mut work = context(digits, order)?;
        let (path, displacement) = parameterize(from, to, &mut work)?;
        let p = self.compose_at(&path, digits)?;
        let unit = Complex::new(
            Ball::new(Decimal::ZERO, Decimal::ONE)?,
            Ball::new(Decimal::ZERO, Decimal::ZERO)?,
        );
        let (q, tail) = p.truncated_exp_on(order, &unit, digits)?;
        let average = average(&q, tail, &mut work)?;
        Ok(average.mul_with(&displacement, &mut out)?)
    }
}

// z(t) = (a + b)/2 + t (b − a)/2 for −1 ≤ t ≤ 1. Subtract the exact
// endpoint coordinates before rounding their difference. Divide each
// endpoint by two first for the midpoint to avoid overflow of a + b.
fn parameterize(
    from: &Complex<Decimal>,
    to: &Complex<Decimal>,
    cx: &mut Context,
) -> Result<(ComplexBallPolynomial, Coefficient), RealError> {
    let two = Bounds::singleton(Decimal::from(2))?;
    let mut axis = |a: &Decimal, b: &Decimal| -> Result<_, ConversionError> {
        let x = Bounds::singleton(a.clone())?;
        let y = Bounds::singleton(b.clone())?;
        let delta = y.sub_with(&x, cx)?;
        let half = delta.div_with(&two, cx)?;
        let left = x.div_with(&two, cx)?;
        let right = y.div_with(&two, cx)?;
        let mid = left.add_with(&right, cx)?;
        Ok((
            Ball::from_interval_with(mid, cx)?,
            Ball::from_interval_with(half, cx)?,
            Ball::from_interval_with(delta, cx)?,
        ))
    };
    let (x, dx, u) = axis(&from.re, &to.re)?;
    let (y, dy, v) = axis(&from.im, &to.im)?;
    let path = ComplexBallPolynomial::new(&[Complex::new(dx, dy), Complex::new(x, y)])?;
    Ok((path, Complex::new(u, v)))
}

// The average of t^j on [−1, 1] vanishes for odd j and equals
// 1/(j+1) otherwise. The averaged tail has modulus at most the same
// uniform bound, before multiplication by the signed displacement.
fn average(
    q: &ComplexBallPolynomial,
    tail: Decimal,
    cx: &mut Context,
) -> Result<Coefficient, ConversionError> {
    let mut total = real(Decimal::ZERO)?;
    for (j, c) in q.coefficients.iter().rev().enumerate().step_by(2) {
        let d = Ball::new(Decimal::from(j + 1), Decimal::ZERO)?;
        let term = Complex::new(c.re.div_with(&d, cx)?, c.im.div_with(&d, cx)?);
        total = total.add_with(&term, cx)?;
    }
    let pad = Ball::new(Decimal::ZERO, tail)?;
    total.add_with(&Complex::new(pad.clone(), pad), cx)
}
