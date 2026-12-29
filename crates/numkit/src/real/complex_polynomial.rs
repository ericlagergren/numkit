//! Finite polynomials with independent Cartesian complex coefficients.

mod product;
mod winding;
use alloc::vec::Vec;

pub use product::TruncatedComplexPolynomial;

use crate::{
    Ball, Complex, Context, ConversionError, Decimal, real::RealError,
};

/// Highest supported degree and series order.
const DEGREE: usize = 64;

/// Check the order and precision, then make a context.
pub(super) fn context(precision: usize, order: usize) -> Result<Context, RealError> {
    if order > DEGREE || !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    Context::new(precision).map_err(|_| RealError::Limit)
}

mod analytic_integral;
mod exponential;
mod formal;
mod guarded;
mod hyperbolic;
mod tangent;

/// A complex ball coefficient.
type Coefficient = Complex<Ball<Decimal>>;

mod radius;
mod roots;

/// A univariate polynomial of degree at most 64 with complex box coefficients.
///
/// As for [`crate::real::BallPolynomial`], supply coefficients in descending
/// powers. An empty slice represents zero. Reusing an input may lose
/// correlations between terms. Every result encloses all choices of
/// coefficients and argument in the original boxes.
///
/// Use 1 through 4096 significant digits. Retain the original inputs for
/// a higher precision retry.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::ComplexBallPolynomial;
///
/// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
/// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
/// let i = Complex::new(zero.clone(), one.clone());
/// let unit = Complex::new(one, zero.clone());
/// // f(z) = z² + 1
/// let f = ComplexBallPolynomial::new(&[unit.clone(), Complex::new(zero.clone(), zero), unit])?;
/// let (value, slope) = f.evaluate_with_derivative_at(&i, 16)?;
/// assert!(value.contains_zero());
/// assert!(slope.contains(&Complex::new(Decimal::ZERO, Decimal::from(2))));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct ComplexBallPolynomial {
    /// Coefficients in descending powers, with no exact leading zeros.
    coefficients: Vec<Coefficient>,
}

impl ComplexBallPolynomial {
    /// Copy the coefficients, removing only leading singleton zeros.
    /// A leading box that merely contains zero still counts toward the degree.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for more than 65 supplied coefficients,
    /// including leading zeros.
    pub fn new(coefficients: &[Coefficient]) -> Result<Self, RealError> {
        if coefficients.len() > DEGREE + 1 {
            return Err(RealError::Limit);
        }
        Ok(Self::normalized(coefficients.to_vec()))
    }

    /// Drop exact leading zeros.
    fn normalized(mut coefficients: Vec<Coefficient>) -> Self {
        let zeros = coefficients.iter().take_while(|c| is_zero(c)).count();
        coefficients.drain(..zeros);
        Self { coefficients }
    }

    /// Normalized coefficients in descending powers.
    pub fn coefficients(&self) -> &[Coefficient] {
        &self.coefficients
    }

    /// Largest possible degree. The leading box may still contain zero.
    const fn degree_bound(&self) -> usize {
        self.coefficients.len().saturating_sub(1)
    }

    /// Enclose the values over the entire argument box by Horner evaluation.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable arithmetic results.
    pub fn evaluate_at(&self, z: &Coefficient, precision: usize) -> Result<Coefficient, RealError> {
        Ok(self.horner::<false>(z, precision)?.0)
    }

    /// Enclose both the values and the complex derivatives in one Horner pass.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable arithmetic results.
    pub fn evaluate_with_derivative_at(
        &self,
        z: &Coefficient,
        precision: usize,
    ) -> Result<(Coefficient, Coefficient), RealError> {
        self.horner::<true>(z, precision)
    }

    /// Evaluate at `z`. The second result is the derivative if `DERIVATIVE`.
    fn horner<const DERIVATIVE: bool>(
        &self,
        z: &Coefficient,
        precision: usize,
    ) -> Result<(Coefficient, Coefficient), RealError> {
        let mut cx = context(precision, 0)?;
        let mut value = real(Decimal::ZERO)?;
        let mut slope = value.clone();
        for c in &self.coefficients {
            if DERIVATIVE {
                // Differentiate z v(z) + c before replacing v.
                slope = slope.mul_with(z, &mut cx)?.add_with(&value, &mut cx)?;
            }
            value = value.mul_with(z, &mut cx)?.add_with(c, &mut cx)?;
        }
        Ok((value, slope))
    }

    /// Enclose the coefficients of the sum.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable arithmetic results.
    pub fn add_at(&self, rhs: &Self, precision: usize) -> Result<Self, RealError> {
        self.combine(rhs, precision, false)
    }

    /// Enclose the difference, treating the operands as independent.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable arithmetic results.
    pub fn sub_at(&self, rhs: &Self, precision: usize) -> Result<Self, RealError> {
        self.combine(rhs, precision, true)
    }

    /// Add the coefficients of `rhs`, or subtract them.
    fn combine(&self, rhs: &Self, precision: usize, subtract: bool) -> Result<Self, RealError> {
        let mut cx = context(precision, 0)?;
        let zero = real(Decimal::ZERO)?;
        let mut left = self.coefficients.iter().rev();
        let mut right = rhs.coefficients.iter().rev();
        let len = left.len().max(right.len());
        let mut result = Vec::with_capacity(len);
        for _ in 0..len {
            let a = left.next().unwrap_or(&zero);
            let b = right.next().unwrap_or(&zero);
            result.push(if subtract {
                a.sub_with(b, &mut cx)?
            } else {
                a.add_with(b, &mut cx)?
            });
        }
        result.reverse();
        Ok(Self::normalized(result))
    }

    /// Enclose the full product.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision or a sum of
    /// degree bounds above 64. Propagates unrepresentable results.
    pub fn mul_at(&self, rhs: &Self, precision: usize) -> Result<Self, RealError> {
        let order = self
            .degree_bound()
            .checked_add(rhs.degree_bound())
            .ok_or(RealError::Limit)?;
        self.mul_truncated_at(rhs, order, precision)
    }

    /// Formal product modulo z^(order + 1). Order zero retains the
    /// constant term. No bound on discarded terms is implied.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision or order above
    /// 64. Propagates unrepresentable results.
    pub fn mul_truncated_at(
        &self,
        rhs: &Self,
        order: usize,
        precision: usize,
    ) -> Result<Self, RealError> {
        let mut cx = context(precision, order)?;
        let terms = convolve(&self.coefficients, &rhs.coefficients, order, &mut cx)?;
        Ok(Self::normalized(terms))
    }

    /// Enclose the coefficients of `self(inner(z))` by polynomial Horner
    /// evaluation, including a possible nonzero inner constant.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision or a product of
    /// degree bounds above 64. Propagates unrepresentable results.
    pub fn compose_at(&self, inner: &Self, precision: usize) -> Result<Self, RealError> {
        let bound = self
            .degree_bound()
            .checked_mul(inner.degree_bound())
            .ok_or(RealError::Limit)?;
        let mut cx = context(precision, bound)?;
        let mut result = Vec::new();
        for coefficient in &self.coefficients {
            result = convolve(&result, &inner.coefficients, DEGREE, &mut cx)?;
            if let Some(constant) = result.last_mut() {
                *constant = constant.add_with(coefficient, &mut cx)?;
            } else {
                result.push(real(Decimal::ZERO)?.add_with(coefficient, &mut cx)?);
            }
        }
        Ok(Self::normalized(result))
    }

    /// Enclose the Taylor shift `self(z + shift)`. The coefficient of zᵏ
    /// encloses the k-th complex derivative at the shift divided by k!.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable arithmetic results.
    pub fn taylor_shift_at(
        &self,
        shift: &Coefficient,
        precision: usize,
    ) -> Result<Self, RealError> {
        self.compose_at(
            &Self::new(&[real(Decimal::ONE)?, shift.clone()])?,
            precision,
        )
    }
}

mod disk;
pub use disk::{DiskRefinement, DiskRefinementStop};

/// Whether `z` is exactly zero.
fn is_zero(z: &Coefficient) -> bool {
    z.re.is_singleton() && z.im.is_singleton() && z.contains_zero()
}

/// An exact real coefficient.
fn real(value: Decimal) -> Result<Coefficient, ConversionError> {
    Ok(Complex::new(
        Ball::new(value, Decimal::ZERO)?,
        Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    ))
}

/// Multiply two polynomials, keeping powers through `order`.
/// Visit powers from the constant up. Each pair contributes to degree i + j.
/// Stopping the inner loop at the output length discards high powers only.
fn convolve(
    left: &[Coefficient],
    right: &[Coefficient],
    order: usize,
    cx: &mut Context,
) -> Result<Vec<Coefficient>, ConversionError> {
    if left.is_empty() || right.is_empty() {
        return Ok(Vec::new());
    }
    let len = (left.len() + right.len() - 1).min(order + 1);
    let mut result = alloc::vec![real(Decimal::ZERO)?; len];
    for (i, a) in left.iter().rev().take(len).enumerate() {
        for (slot, b) in result.iter_mut().rev().skip(i).zip(right.iter().rev()) {
            *slot = slot.add_with(&a.mul_with(b, cx)?, cx)?;
        }
    }
    Ok(result)
}

mod integral;
mod inverse_tangents;
