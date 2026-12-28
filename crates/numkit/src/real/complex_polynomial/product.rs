//! Uniform enclosures of the high terms of finite complex products.

use super::{Coefficient, ComplexBallPolynomial, RealError, context, is_zero, real};
use crate::{Context, ConversionError, Decimal};

impl ComplexBallPolynomial {
    /// Retain powers through `order` and enclose the discarded terms
    /// everywhere on the closed Cartesian `domain`. Both factors are
    /// finite polynomials with independent coefficient boxes.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let unit = Complex::new(one.clone(), zero.clone());
    /// let i = Complex::new(zero, one);
    /// let f = ComplexBallPolynomial::new(&[unit.clone(), unit])?;
    /// // (1 + z)² = 1 + 2z + z². At i the discarded square is −1.
    /// let model = f.truncated_product_on(&f, 1, &i, 16)?;
    /// assert!(model.tail().contains(&Complex::new(-Decimal::ONE, Decimal::ZERO)));
    /// assert!(model.bounds_at(16)?.contains(&Complex::new(Decimal::ZERO, Decimal::from(2))));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for orders above 64 or precision
    /// outside 1 through 4096 digits. Propagates unrepresentable bounds.
    pub fn truncated_product_on(
        &self,
        rhs: &Self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<TruncatedComplexPolynomial, RealError> {
        let polynomial = self.mul_truncated_at(rhs, order, precision)?;
        let mut cx = context(precision, order)?;
        let tail = discarded(
            &self.coefficients,
            &rhs.coefficients,
            order + 1,
            domain,
            &mut cx,
        )?;
        Ok(TruncatedComplexPolynomial {
            polynomial,
            tail,
            domain: domain.clone(),
        })
    }
}

/// Retained complex coefficients and an additive error box on a fixed domain.
///
/// The tail covers values of the discarded terms, with no guarantee
/// about derivatives or errors already present in an input approximation.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct TruncatedComplexPolynomial {
    /// The retained terms.
    polynomial: ComplexBallPolynomial,
    /// A box containing every value of the discarded terms.
    tail: Coefficient,
    /// Where the tail is valid.
    domain: Coefficient,
}

impl TruncatedComplexPolynomial {
    /// Polynomial through the requested order.
    pub const fn polynomial(&self) -> &ComplexBallPolynomial {
        &self.polynomial
    }

    /// Uniform additive enclosure on [`Self::domain`].
    pub const fn tail(&self) -> &Coefficient {
        &self.tail
    }

    /// Original Cartesian domain, including its boundary.
    pub const fn domain(&self) -> &Coefficient {
        &self.domain
    }

    /// Enclose the full product on the original domain.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision and unrepresentable arithmetic results.
    pub fn bounds_at(&self, precision: usize) -> Result<Coefficient, RealError> {
        self.bounds_on(&self.domain, precision)
    }

    /// Restrict the argument to a sub-box. The original coefficient
    /// enclosures and uniform tail remain unchanged.
    ///
    /// # Errors
    ///
    /// In addition to the errors of [`Self::bounds_at`], returns
    /// [`RealError::Domain`] for an input extending outside the domain.
    pub fn bounds_on(
        &self,
        input: &Coefficient,
        precision: usize,
    ) -> Result<Coefficient, RealError> {
        let mut cx = context(precision, 0)?;
        if !self.domain.contains_box(input) {
            return Err(RealError::Domain);
        }
        let value = self.polynomial.evaluate_at(input, precision)?;
        Ok(value.add_with(&self.tail, &mut cx)?)
    }
}

/// Enclose the terms of a product from degree `m` on.
/// Write Aₖ(z) = aₖ + z aₖ₊₁ + … and similarly for Bₖ. The discarded
/// terms are zᵐ (Aₘ B₀ + Σ_{i<m} aᵢ Bₘ₋ᵢ). Visit the B suffixes in one
/// Horner pass and never divide by z, even when the box contains zero.
#[expect(
    clippy::indexing_slicing,
    reason = "the loop condition gives i < a.len()"
)]
fn discarded(
    a: &[Coefficient],
    b: &[Coefficient],
    m: usize,
    z: &Coefficient,
    cx: &mut Context,
) -> Result<Coefficient, ConversionError> {
    let zero = real(Decimal::ZERO)?;
    if a.is_empty() || b.is_empty() || a.len() + b.len() <= m + 1 || is_zero(z) {
        return Ok(zero);
    }
    let mut suffix = zero.clone();
    let mut sum = zero.clone();
    for (j, right) in b.iter().rev().enumerate().rev() {
        if j + a.len() <= m {
            break;
        }
        suffix = suffix.mul_with(z, cx)?.add_with(right, cx)?;
        if j == 0 {
            // All left powers from degree m onward pair with the full B.
            let mut high = zero.clone();
            for left in a.iter().take(a.len() - m) {
                high = high.mul_with(z, cx)?.add_with(left, cx)?;
            }
            sum = sum.add_with(&high.mul_with(&suffix, cx)?, cx)?;
        } else if let Some(i) = m.checked_sub(j) {
            // The loop condition gives i < a.len().
            let left = &a[a.len() - 1 - i];
            sum = sum.add_with(&left.mul_with(&suffix, cx)?, cx)?;
        }
    }
    if is_zero(&sum) {
        return Ok(zero);
    }
    for _ in 0..m {
        sum = sum.mul_with(z, cx)?;
    }
    Ok(sum)
}
