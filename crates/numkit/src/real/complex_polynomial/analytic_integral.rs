//! Integrals of analytic functions on complex polynomial segments.
use super::{Coefficient, ComplexBallPolynomial, RealError, context, real};
use crate::{Ball, Complex, Context, ConversionError, Decimal, real::Bounds};

/// The functions integrated term by term.
enum Integrand {
    /// exp(P).
    Exponential,
    /// 1/P.
    Reciprocal,
    /// ln(P).
    Logarithm,
}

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
    /// use numkit::real::ComplexBallPolynomial;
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
    /// # Ok::<(), numkit::real::RealError>(())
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
        self.integral_single(from, to, order, precision, Integrand::Exponential)
    }

    /// Enclose the oriented integral of 1/P(z) dz on the straight
    /// segment with the given exact decimal endpoints. A uniform
    /// [reciprocal remainder](Self::truncated_recip_on) bounds the
    /// effect of discarded terms for every fixed coefficient choice.
    /// Equal endpoints give zero without testing the integrand.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal as D};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    /// let zero = Ball::new(D::ZERO, D::ZERO)?;
    /// let one = Complex::new(Ball::new(D::ONE, D::ZERO)?, zero.clone());
    /// let p = ComplexBallPolynomial::new(&[
    ///     one.clone(), Complex::new(zero.clone(), zero), one,
    /// ])?;
    /// let a = Complex::new(D::ZERO, D::ZERO);
    /// let b = Complex::new(D::ONE, D::ZERO);
    /// // Integral of 1/(1+z²) on [0, 1] is π/4.
    /// let value = p.integral_recip_between(&a, &b, 32, 16)?;
    /// assert!(value.re.center() > &D::new(78, 2));
    /// assert!(value.im.contains(&D::ZERO));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A midpoint box equal to zero gives [`RealError::Domain`].
    /// If the midpoint box might include zero or the disk test cannot
    /// exclude a pole, returns [`RealError::Unresolved`]. This sufficient
    /// check can fail for a regular segment. The endpoint, order and
    /// precision limits of [`Self::integral_exp_between`] apply.
    /// Composition and arithmetic errors propagate.
    pub fn integral_recip_between(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
    ) -> Result<Coefficient, RealError> {
        self.integral_single(from, to, order, precision, Integrand::Reciprocal)
    }

    /// Enclose the oriented integral of the principal logarithm of P(z)
    /// along a straight segment with exact decimal endpoints. The
    /// [logarithm remainder](Self::truncated_ln_on) requires clearance
    /// from the closed nonpositive real axis over a disk covering the
    /// segment. Equal endpoints give zero without testing the integrand.
    ///
    /// # Errors
    ///
    /// A midpoint box entirely on the cut gives [`RealError::Domain`].
    /// Partial or possible contact with the cut gives
    /// [`RealError::Unresolved`]. Uses the same endpoint, order,
    /// precision and arithmetic checks as [`Self::integral_recip_between`].
    pub fn integral_ln_between(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
    ) -> Result<Coefficient, RealError> {
        self.integral_single(from, to, order, precision, Integrand::Logarithm)
    }

    /// Integrate one function of P along a segment.
    fn integral_single(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
        integrand: Integrand,
    ) -> Result<Coefficient, RealError> {
        let Some(mut line) = self.on_segment(from, to, order, precision)? else {
            return Ok(real(Decimal::ZERO)?);
        };
        let value = line.series_average(integrand)?;
        Ok(line.integrate(&value)?)
    }

    /// Enclose the integrals of sin(P(z)) and cos(P(z)) in radians,
    /// in that order, over a straight segment with exact decimal endpoints.
    /// Both results include the signed displacement and the full error
    /// from the two exponential averages at ±iP. Cancellation can widen
    /// relative errors, especially for small arguments.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let p = ComplexBallPolynomial::new(&[one, Complex::new(zero.clone(), zero)])?;
    /// let a = Complex::new(-Decimal::ONE, Decimal::ZERO);
    /// let b = Complex::new(Decimal::ONE, Decimal::ZERO);
    /// let (s, c) = p.integral_sin_cos_between(&a, &b, 12, 18)?;
    /// assert!(s.contains_zero());
    /// assert!(c.re.center() > &Decimal::ONE);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::integral_exp_between`], including failures of
    /// either exponential and intermediate arithmetic.
    pub fn integral_sin_cos_between(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
    ) -> Result<(Coefficient, Coefficient), RealError> {
        self.integral_pair(from, to, order, precision, true)
    }

    /// Enclose the integrals of sinh(P(z)) and cosh(P(z)), in that order,
    /// along the oriented straight segment. Use exponential averages at ±P,
    /// including both analytic tails. Cancellation in their difference can
    /// reduce relative accuracy for small arguments.
    ///
    /// # Errors
    ///
    /// As for [`Self::integral_sin_cos_between`].
    pub fn integral_sinh_cosh_between(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
    ) -> Result<(Coefficient, Coefficient), RealError> {
        self.integral_pair(from, to, order, precision, false)
    }

    /// Integrate sin(P) and cos(P) along a segment, or sinh(P) and cosh(P)
    /// if not `circular`.
    fn integral_pair(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
        circular: bool,
    ) -> Result<(Coefficient, Coefficient), RealError> {
        let Some(mut line) = self.on_segment(from, to, order, precision)? else {
            let zero = real(Decimal::ZERO)?;
            return Ok((zero.clone(), zero));
        };
        if circular {
            // Multiply by i exactly, preserving both radii.
            for z in &mut line.argument.coefficients {
                core::mem::swap(&mut z.re, &mut z.im);
                z.re = negative(&z.re)?;
            }
        }
        let positive = half(line.series_average(Integrand::Exponential)?, &mut line.work)?;
        for z in &mut line.argument.coefficients {
            z.re = negative(&z.re)?;
            z.im = negative(&z.im)?;
        }
        let opposite = half(line.series_average(Integrand::Exponential)?, &mut line.work)?;
        let mut odd = positive.sub_with(&opposite, &mut line.work)?;
        let even = positive.add_with(&opposite, &mut line.work)?;
        if circular {
            // sin(P) = −i sinh(iP), cos(P) = cosh(iP).
            core::mem::swap(&mut odd.re, &mut odd.im);
            odd.im = negative(&odd.im)?;
        }
        Ok((line.integrate(&odd)?, line.integrate(&even)?))
    }

    /// Compose P with a segment. Equal endpoints return `None`.
    fn on_segment(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        order: usize,
        precision: usize,
    ) -> Result<Option<Segment>, RealError> {
        let out = context(precision, order)?;
        for z in [from, to] {
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err(RealError::Domain);
            }
        }
        if from == to {
            return Ok(None);
        }
        let digits = (precision + 24).min(4096);
        let mut work = context(digits, order)?;
        let (path, displacement) = parameterize(from, to, &mut work)?;
        Ok(Some(Segment {
            argument: self.compose_at(&path, digits)?,
            displacement,
            order,
            work,
            out,
        }))
    }
}

/// A polynomial on a segment parameterized by [−1, 1].
struct Segment {
    /// P as a polynomial in the parameter.
    argument: ComplexBallPolynomial,
    /// The endpoint minus the starting point.
    displacement: Coefficient,
    /// Highest power kept in the integrand.
    order: usize,
    /// Context with guard digits.
    work: Context,
    /// Context for results.
    out: Context,
}

impl Segment {
    /// Average of the integrand over the segment.
    fn series_average(&mut self, integrand: Integrand) -> Result<Coefficient, RealError> {
        let unit = Complex::new(
            Ball::new(Decimal::ZERO, Decimal::ONE)?,
            Ball::new(Decimal::ZERO, Decimal::ZERO)?,
        );
        let digits = self.work.precision();
        let p = &self.argument;
        let (q, tail) = match integrand {
            Integrand::Exponential => p.truncated_exp_on(self.order, &unit, digits)?,
            Integrand::Reciprocal => p.truncated_recip_on(self.order, &unit, digits)?,
            Integrand::Logarithm => p.truncated_ln_on(self.order, &unit, digits)?,
        };
        Ok(average(&q, tail, &mut self.work)?)
    }

    /// Turn an average over the segment into an integral.
    fn integrate(&mut self, value: &Coefficient) -> Result<Coefficient, ConversionError> {
        value.mul_with(&self.displacement, &mut self.out)
    }
}

/// Negate exactly.
fn negative(x: &Ball<Decimal>) -> Result<Ball<Decimal>, ConversionError> {
    Ball::new(-x.center(), x.radius().clone())
}

/// Divide both components by two.
fn half(z: Coefficient, cx: &mut Context) -> Result<Coefficient, ConversionError> {
    let two = Ball::new(Decimal::from(2), Decimal::ZERO)?;
    Ok(Complex::new(
        z.re.div_with(&two, cx)?,
        z.im.div_with(&two, cx)?,
    ))
}

/// The path from `from` to `to`, and its displacement.
/// z(t) = (a + b)/2 + t (b − a)/2 for −1 ≤ t ≤ 1. Subtract the exact
/// endpoint coordinates before rounding their difference. Divide each
/// endpoint by two first for the midpoint to avoid overflow of a + b.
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

/// Average a polynomial and its tail bound over [−1, 1].
/// The average of t^j on [−1, 1] vanishes for odd j and equals
/// 1/(j+1) otherwise. The averaged tail has modulus at most the same
/// uniform bound, before multiplication by the signed displacement.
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
