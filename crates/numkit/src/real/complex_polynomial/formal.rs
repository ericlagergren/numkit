//! Complex coefficient enclosures in the quotient by z^(order + 1).
use alloc::{vec, vec::Vec};

use super::{Coefficient, ComplexBallPolynomial, context, is_zero, real};
use crate::{
    Ball, Context, ConversionError, Decimal,
    real::{ComplexBoxFunctions, ComplexBoxLog, LogRange, RealError},
};

/// Require an analytic principal branch for every constant in the box.
pub(super) fn off_cut(c: &Coefficient) -> Result<(), RealError> {
    if c.im.contains(&Decimal::ZERO) && c.re.center() <= c.re.radius() {
        let on_cut = c.im.is_singleton() && c.re.center() <= &-c.re.radius();
        return Err(if on_cut {
            RealError::Domain
        } else {
            RealError::Unresolved
        });
    }
    Ok(())
}

/// Formal coefficients about zero through degree `order` (0 to 64).
/// The constant term selects the local branch. No convergence radius
/// or bound for discarded terms is implied. Use 1 through 4096 digits.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::ComplexBallPolynomial;
///
/// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
/// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
/// let i = Complex::new(zero.clone(), one.clone());
/// let unit = Complex::new(one, zero.clone());
/// let neg = Ball::new(-Decimal::ONE, Decimal::ZERO)?;
/// let f = ComplexBallPolynomial::new(&[Complex::new(zero.clone(), neg.clone()), unit.clone()])?;
/// // 1/(1 − iz) = 1 + iz − z² modulo z³.
/// let r = f.recip_series_at(2, 16)?;
/// assert_eq!(r.coefficients(), &[Complex::new(neg, zero), i, unit]);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
impl ComplexBallPolynomial {
    /// Enclose the reciprocal coefficients.
    ///
    /// # Errors
    ///
    /// A constant term equal to zero gives [`RealError::Domain`]. A
    /// constant box containing zero and other points gives
    /// [`RealError::Unresolved`]. Invalid order or precision and
    /// arithmetic limits propagate.
    pub fn recip_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let mut s = Series::new(self, order, precision)?;
        let terms = s.reciprocal(s.order + 1)?;
        s.finish(terms)
    }

    /// Enclose the coefficients of the complex exponential.
    ///
    /// # Errors
    ///
    /// Rejects invalid order or precision. Arithmetic and
    /// [`ComplexBoxFunctions::exp_at`] limits propagate.
    pub fn exp_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let mut s = Series::new(self, order, precision)?;
        let mut y = vec![s.constant.exp_at(s.work.precision())?];
        let derivative = s.derivative()?;
        for n in 1..=s.order {
            // y' = f' y.
            y.push(integrated(&derivative, &y, n, false, &mut s.work)?);
        }
        s.finish(y)
    }

    /// Enclose the coefficients of the principal logarithm. The constant
    /// box must avoid the closed nonpositive real axis, even at order zero.
    ///
    /// # Errors
    ///
    /// A constant box entirely on the cut gives [`RealError::Domain`].
    /// Partial contact with the cut gives [`RealError::Unresolved`].
    /// Invalid order or precision, arithmetic and [`ComplexBoxLog::ln_at`]
    /// limits propagate.
    pub fn ln_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let mut s = Series::new(self, order, precision)?;
        let c = &s.constant;
        off_cut(c)?;
        let LogRange::Single(l) = c.ln_at(s.work.precision())? else {
            return Err(RealError::Unresolved);
        };
        let mut y = vec![Coefficient::new(
            Ball::from_interval_with(l.re, &mut s.work)?,
            Ball::from_interval_with(l.im, &mut s.work)?,
        )];
        if s.order > 0 {
            // y' = f' / f. Only order coefficients of 1/f are needed.
            let inverse = s.reciprocal(s.order)?;
            let derivative = s.derivative()?;
            for n in 1..=s.order {
                y.push(integrated(&derivative, &inverse, n, false, &mut s.work)?);
            }
        }
        s.finish(y)
    }

    /// Enclose sine and cosine coefficients in radians, in that order.
    ///
    /// # Errors
    ///
    /// Rejects invalid order or precision. Arithmetic and
    /// [`ComplexBoxFunctions::sin_cos_at`] limits propagate.
    pub fn sin_cos_series_at(
        &self,
        order: usize,
        precision: usize,
    ) -> Result<(Self, Self), RealError> {
        let mut s = Series::new(self, order, precision)?;
        let (a, b) = s.constant.sin_cos_at(s.work.precision())?;
        let (mut sin, mut cos) = (vec![a], vec![b]);
        let derivative = s.derivative()?;
        for n in 1..=s.order {
            // sin(f)' = f' cos(f) and cos(f)' = −f' sin(f).
            let a = integrated(&derivative, &cos, n, false, &mut s.work)?;
            let b = integrated(&derivative, &sin, n, true, &mut s.work)?;
            sin.push(a);
            cos.push(b);
        }
        Ok((s.finish(sin)?, s.finish(cos)?))
    }
}

/// A polynomial prepared for the coefficient recurrences.
struct Series {
    /// Constant coefficient.
    constant: Coefficient,
    /// Other coefficients in ascending powers, from degree one.
    tail: Vec<Coefficient>,
    /// Highest power to compute. Zero for a constant.
    order: usize,
    /// Context with guard digits.
    work: Context,
    /// Context for results.
    output: Context,
}

impl Series {
    /// Keep the powers of `f` that affect the result through `order`.
    fn new(f: &ComplexBallPolynomial, order: usize, precision: usize) -> Result<Self, RealError> {
        let output = context(precision, order)?;
        // Limit the working precision to the range of the complex kernels.
        let work = context((precision + 24).min(4096), order)?;
        let mut terms = f.coefficients.iter().rev();
        let constant = match terms.next() {
            Some(c) => c.clone(),
            None => real(Decimal::ZERO)?,
        };
        let tail: Vec<_> = terms.take(order).cloned().collect();
        Ok(Self {
            constant,
            order: if tail.is_empty() { 0 } else { order },
            tail,
            work,
            output,
        })
    }

    /// Round ascending coefficients to the output precision.
    fn finish(&mut self, terms: Vec<Coefficient>) -> Result<ComplexBallPolynomial, RealError> {
        let zero = real(Decimal::ZERO)?;
        let coefficients = terms
            .into_iter()
            .rev()
            .map(|x| x.add_with(&zero, &mut self.output))
            .collect::<Result<_, _>>()?;
        Ok(ComplexBallPolynomial::normalized(coefficients))
    }

    /// Coefficients of the derivative in ascending powers.
    fn derivative(&mut self) -> Result<Vec<Coefficient>, ConversionError> {
        self.tail
            .iter()
            .enumerate()
            .map(|(k, c)| c.mul_with(&real(Decimal::from(k + 1))?, &mut self.work))
            .collect()
    }

    /// The first `length` coefficients of the reciprocal.
    fn reciprocal(&mut self, length: usize) -> Result<Vec<Coefficient>, RealError> {
        if self.constant.contains_zero() {
            return Err(if is_zero(&self.constant) {
                RealError::Domain
            } else {
                RealError::Unresolved
            });
        }
        let inverse = real(Decimal::ONE)?.div_with(&self.constant, &mut self.work)?;
        let mut q = vec![inverse];
        let zero = real(Decimal::ZERO)?;
        while q.len() < length {
            // Choose qₙ to cancel degree n in f q.
            let sum = dot(&self.tail, &q, &mut self.work)?;
            let neg = zero.sub_with(&sum, &mut self.work)?;
            q.push(neg.div_with(&self.constant, &mut self.work)?);
        }
        Ok(q)
    }
}

/// Coefficient of degree `right.len() - 1` in the product of two series.
fn dot(
    left: &[Coefficient],
    right: &[Coefficient],
    cx: &mut Context,
) -> Result<Coefficient, ConversionError> {
    let mut sum = real(Decimal::ZERO)?;
    for (a, b) in left.iter().zip(right.iter().rev()) {
        sum = sum.add_with(&a.mul_with(b, cx)?, cx)?;
    }
    Ok(sum)
}

/// Degree `n` of the antiderivative of a product, optionally negated.
#[expect(clippy::indexing_slicing, reason = "callers have at least n values")]
fn integrated(
    derivative: &[Coefficient],
    values: &[Coefficient],
    n: usize,
    negate: bool,
    cx: &mut Context,
) -> Result<Coefficient, ConversionError> {
    let term = dot(derivative, &values[..n], cx)?;
    let divisor = if negate { -(n as i32) } else { n as i32 };
    term.div_with(&real(Decimal::from(divisor))?, cx)
}
