//! Coefficient enclosures in the quotient by x^(order + 1).

use alloc::vec::Vec;

use super::{BallPolynomial, context, guard_context};
use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Select the initial ranges and the sign in the cosine derivative.
#[derive(Clone, Copy)]
pub(super) enum Pair {
    /// Sine and cosine, with a negative sign.
    Circular,
    /// Hyperbolic sine and cosine, with a positive sign.
    Hyperbolic,
}

/// Enclose formal coefficients through degree `order` about zero. These
/// results carry no bound on the discarded analytic tail. Evaluating a
/// returned polynomial at a point need not enclose the original function
/// there.
///
/// ```
/// use numkit::{Ball, Decimal};
/// use numkit::real::BallPolynomial;
///
/// let point = |x: i32| Ball::new(Decimal::from(x), Decimal::ZERO);
/// let p = BallPolynomial::new(&[point(-1)?, point(1)?])?;
/// // 1/(1 − x) = 1 + x + x² modulo x³.
/// let q = p.recip_series_at(2, 16)?;
/// assert_eq!(q.coefficients(), &[point(1)?, point(1)?, point(1)?]);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
impl BallPolynomial {
    /// Enclose the coefficients of the reciprocal.
    ///
    /// # Errors
    ///
    /// A zero constant term gives [`RealError::Domain`]. A constant
    /// interval containing both zero and nonzero values gives
    /// [`RealError::Unresolved`]. Rejects invalid order or precision
    /// and propagates unrepresentable bounds.
    pub fn recip_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let mut s = Series::new(self, order, precision)?;
        let q = s.reciprocal(s.order + 1)?;
        Self::from_terms(q, &mut s.output)
    }

    /// Enclose the coefficients of the natural exponential.
    ///
    /// # Errors
    ///
    /// Rejects invalid order or precision and propagates uncertified
    /// constant terms and unrepresentable bounds.
    pub fn exp_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let mut s = Series::new(self, order, precision)?;
        let mut y = Vec::new();
        y.try_reserve_exact(s.order + 1)
            .map_err(|_| RealError::Limit)?;
        y.push(s.constant.exp_with(&mut s.work)?);
        let derivative = s.derivative()?;
        for n in 1..=s.order {
            // y' = p' y.
            y.push(integrated(&derivative, &y, n, &mut s.work)?);
        }
        Self::from_terms(y, &mut s.output)
    }

    /// Enclose the coefficients of the real natural logarithm.
    ///
    /// # Errors
    ///
    /// A nonpositive constant interval gives [`RealError::Domain`].
    /// An interval containing both positive and nonpositive values
    /// gives [`RealError::Unresolved`]. Rejects invalid order or precision
    /// and propagates uncertified constant terms and unrepresentable bounds.
    pub fn ln_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let mut s = Series::new(self, order, precision)?;
        let (lo, hi) = s.constant.as_bounds();
        if *hi <= Decimal::ZERO {
            return Err(RealError::Domain);
        }
        if *lo <= Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        let mut y = Vec::new();
        y.try_reserve_exact(s.order + 1)
            .map_err(|_| RealError::Limit)?;
        y.push(s.constant.ln_with(&mut s.work)?);
        if s.order != 0 {
            // y' = p' / p, so the reciprocal needs only n terms.
            let q = s.reciprocal(s.order)?;
            let derivative = s.derivative()?;
            for n in 1..=s.order {
                y.push(integrated(&derivative, &q, n, &mut s.work)?);
            }
        }
        Self::from_terms(y, &mut s.output)
    }

    /// Enclose the sine and cosine coefficients, in that order. Angles
    /// are in radians. The constant enclosures include interior extrema.
    ///
    /// # Errors
    ///
    /// Rejects invalid order or precision, exhausted argument reduction
    /// or unrepresentable bounds.
    pub fn sin_cos_series_at(
        &self,
        order: usize,
        precision: usize,
    ) -> Result<(Self, Self), RealError> {
        self.pair_series(order, precision, Pair::Circular)
    }

    /// Enclose the coefficients of sinh(P) and cosh(P), in that order.
    /// The constant enclosure for cosh includes the minimum at zero.
    /// For a uniform tail bound, use [`Self::truncated_sinh_cosh_on`].
    ///
    /// # Errors
    ///
    /// Rejects invalid order or precision, exhausted argument reduction
    /// or unrepresentable bounds.
    pub fn sinh_cosh_series_at(
        &self,
        order: usize,
        precision: usize,
    ) -> Result<(Self, Self), RealError> {
        self.pair_series(order, precision, Pair::Hyperbolic)
    }

    /// Integrate the two coupled derivatives one coefficient at a time.
    pub(super) fn pair_series(
        &self,
        order: usize,
        precision: usize,
        pair: Pair,
    ) -> Result<(Self, Self), RealError> {
        let mut s = Series::new(self, order, precision)?;
        let argument = RealSet::from(s.constant.clone());
        let p = s.work.precision();
        let initial = match pair {
            Pair::Circular => (argument.sin_at(p)?, argument.cos_at(p)?),
            Pair::Hyperbolic => (argument.sinh_at(p)?, argument.cosh_at(p)?),
        };
        let (SetImage::Defined(sine), SetImage::Defined(cosine)) = initial else {
            return Err(RealError::Unresolved);
        };
        let mut sin = Vec::new();
        sin.try_reserve_exact(s.order + 1)
            .map_err(|_| RealError::Limit)?;
        sin.push(sine);
        let mut cos = Vec::new();
        cos.try_reserve_exact(s.order + 1)
            .map_err(|_| RealError::Limit)?;
        cos.push(cosine);
        let derivative = s.derivative()?;
        for n in 1..=s.order {
            // s' = p' c and c' = ±p' s. Both use only prior coefficients.
            let a = integrated(&derivative, &cos, n, &mut s.work)?;
            let b = integrated(&derivative, &sin, n, &mut s.work)?;
            sin.push(a);
            cos.push(match pair {
                Pair::Circular => b.try_neg()?,
                Pair::Hyperbolic => b,
            });
        }
        Ok((
            Self::from_terms(sin, &mut s.output)?,
            Self::from_terms(cos, &mut s.output)?,
        ))
    }
}

/// A polynomial prepared for the coefficient recurrences.
struct Series {
    /// Constant coefficient.
    constant: Bounds,
    /// Other coefficients a₁, a₂, ... in ascending powers.
    tail: Vec<Bounds>,
    /// Highest power to compute. Zero for a constant.
    order: usize,
    /// Context with guard digits.
    work: Context,
    /// Context for results.
    output: Context,
}

impl Series {
    /// Keep the powers of `p` that affect the result through `order`.
    fn new(p: &BallPolynomial, order: usize, precision: usize) -> Result<Self, RealError> {
        let output = context(precision, order)?;
        // Guard digits limit widening. Directed bounds ensure containment.
        let mut work = guard_context(&output)?;
        let mut terms = p.terms(order, &mut work)?;
        let constant = if terms.is_empty() {
            Bounds::singleton(Decimal::ZERO)?
        } else {
            terms.remove(0)
        };
        Ok(Self {
            constant,
            order: if terms.is_empty() { 0 } else { order },
            tail: terms,
            work,
            output,
        })
    }

    /// Coefficients of the derivative in ascending powers.
    fn derivative(&mut self) -> Result<Vec<Bounds>, RealError> {
        let mut out = Vec::new();
        out.try_reserve_exact(self.tail.len())
            .map_err(|_| RealError::Limit)?;
        for (i, c) in self.tail.iter().enumerate() {
            out.push(c.mul_with(&integer(i + 1)?, &mut self.work)?);
        }
        Ok(out)
    }

    /// The first `length` coefficients of the reciprocal.
    fn reciprocal(&mut self, length: usize) -> Result<Vec<Bounds>, RealError> {
        if self.constant.contains_zero() {
            return Err(if self.constant.is_singleton() {
                RealError::Domain
            } else {
                RealError::Unresolved
            });
        }
        let mut q = Vec::new();
        q.try_reserve_exact(length).map_err(|_| RealError::Limit)?;
        q.push(integer(1)?.div_with(&self.constant, &mut self.work)?);
        for _ in 1..length {
            // Set coefficient n of p q to zero and solve for qₙ.
            let sum = dot(&self.tail, &q, &mut self.work)?;
            q.push(sum.try_neg()?.div_with(&self.constant, &mut self.work)?);
        }
        Ok(q)
    }
}

/// An exact integer.
fn integer(n: usize) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n))
}

/// Coefficient of degree b.len() - 1 in the product of two series.
/// Missing higher powers of a are zero.
fn dot(a: &[Bounds], b: &[Bounds], cx: &mut Context) -> Result<Bounds, ConversionError> {
    let mut sum = integer(0)?;
    for (left, right) in a.iter().zip(b.iter().rev()) {
        sum = left.mul_add_with(right, &sum, cx)?;
    }
    Ok(sum)
}

/// Degree n of the antiderivative of a b.
#[expect(
    clippy::indexing_slicing,
    reason = "callers have at least n coefficients"
)]
fn integrated(
    a: &[Bounds],
    b: &[Bounds],
    n: usize,
    cx: &mut Context,
) -> Result<Bounds, ConversionError> {
    dot(a, &b[..n], cx)?.div_with(&integer(n)?, cx)
}
