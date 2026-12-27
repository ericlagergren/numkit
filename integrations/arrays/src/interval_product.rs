//! Single-rounding products of real interval matrices.
use std::borrow::Cow;

use numkit::{Context, ConversionError, Decimal, Interval, Status};

use crate::{CheckedMatMul, DotElement, Error};

type Bounds = Interval<Decimal>;

/// Exact bounds of a sum of products of independent real intervals.
///
/// Use with [`crate::CheckedArray::exact_dot`] or
/// [`CheckedMatMul::checked_matmul`] on matrices of `Interval<Decimal>`.
/// Each occurrence represents an independent choice, even when borrowing
/// the same storage twice.
#[derive(Debug, Clone, Default)]
pub struct IntervalDot {
    // Absence distinguishes the first product from adding a zero of
    // arbitrary quantum, which could change a product's representation.
    sum: Option<Bounds>,
}

// Bound work before aligning any coefficients. Only extreme zero
// quanta require a copy of the interval.
fn bounded(x: &Bounds) -> Result<Cow<'_, Bounds>, ConversionError> {
    let (lo, hi) = x.as_bounds();
    let mut normalize = false;
    for value in [lo, hi] {
        if value.is_zero() {
            normalize |= value.scale().unsigned_abs() > 4096;
        } else if value.precision() > 4096 || value.adjusted().unsigned_abs() > 4096 {
            return Err(ConversionError::Range);
        }
    }
    if normalize {
        let canonical = |v: &Decimal| {
            if v.is_zero() {
                Decimal::ZERO
            } else {
                v.clone()
            }
        };
        Ok(Cow::Owned(Bounds::new(canonical(lo), canonical(hi))?))
    } else {
        Ok(Cow::Borrowed(x))
    }
}

impl IntervalDot {
    /// Add the exact range of one product to the running range.
    ///
    /// # Errors
    ///
    /// Returns `Range` for nonzero endpoints with more than 4096 digits
    /// or adjusted exponent outside −4096..=4096. Exact arithmetic errors
    /// also propagate. Failure leaves the accumulator unchanged.
    pub fn add_product(&mut self, a: &Bounds, b: &Bounds) -> Result<(), ConversionError> {
        let (a, b) = (bounded(a)?, bounded(b)?);
        let mut cx = Context::UNLIMITED;
        let next = match &self.sum {
            Some(sum) => a.mul_add_with(&b, sum, &mut cx)?,
            None => a.mul_with(&b, &mut cx)?,
        };
        if cx.status().intersects(Status::INEXACT) {
            return Err(ConversionError::Range);
        }
        self.sum = Some(next);
        Ok(())
    }

    /// Round the exact lower bound down and upper bound up. An empty
    /// sum gives the point zero. Both directions update the context's
    /// status without changing its rounding mode.
    ///
    /// # Errors
    ///
    /// Returns an error if a bound cannot be represented in the context.
    pub fn finish_round(&self, cx: &mut Context) -> Result<Bounds, ConversionError> {
        match &self.sum {
            Some(sum) => sum.round_with(cx),
            None => Bounds::singleton(Decimal::ZERO)?.round_with(cx),
        }
    }
}

impl DotElement for Bounds {
    type Accumulator = IntervalDot;

    fn add_product(state: &mut IntervalDot, a: &Self, b: &Self) -> Result<(), ConversionError> {
        state.add_product(a, b)
    }
}

/// Matrix products with one outward rounding per exact endpoint.
pub trait VerifiedMatMul<Rhs>: CheckedMatMul<Rhs, Bounds, Item = Bounds> {
    /// Enclose each entry of the real matrix product. Input occurrences
    /// vary independently. Aliasing is allowed, but shared uncertainty
    /// can make the result wider than necessary.
    ///
    /// # Errors
    ///
    /// Checks shapes and output capacity before arithmetic. Scalar errors
    /// from [`IntervalDot::add_product`] and [`IntervalDot::finish_round`]
    /// identify the output entry. No partial matrix is returned. Context
    /// flags set before failure remain visible.
    fn verified_matmul(&self, rhs: &Rhs, cx: &mut Context) -> Result<Self::Output, Error> {
        self.checked_matmul(rhs, |dot| dot.finish_round(cx))
    }
}

impl<M, Rhs> VerifiedMatMul<Rhs> for M where M: CheckedMatMul<Rhs, Bounds, Item = Bounds> {}
