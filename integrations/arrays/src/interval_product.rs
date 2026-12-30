//! Single-rounding products of real interval matrices.
use std::borrow::Cow;

use numkit::{Context, ConversionError, Decimal, DecimalSum, Interval, Rounding, Status};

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
    lo: DecimalSum,
    hi: DecimalSum,
}

// Normalize zeros so arbitrary zero quanta do not change product scales.
fn bounded(x: &Bounds) -> Result<Cow<'_, Bounds>, ConversionError> {
    let (lo, hi) = x.as_bounds();
    let normalize = (lo.is_zero() && lo.scale() != 0) || (hi.is_zero() && hi.scale() != 0);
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

fn round_directed(
    sum: &DecimalSum,
    mode: Rounding,
    cx: &mut Context,
) -> Result<Decimal, ConversionError> {
    let mut work = cx.with_rounding(mode);
    work.clear_status();
    let value = sum.finish_round(&mut work);
    let status = work.status();
    cx.raise(status);
    if !value.is_finite() || status.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    Ok(value)
}

impl IntervalDot {
    /// Add the exact range of one product to the running range.
    ///
    /// # Errors
    ///
    /// Propagates exact arithmetic and representation errors. Failure leaves
    /// the accumulator unchanged.
    pub fn add_product(&mut self, a: &Bounds, b: &Bounds) -> Result<(), ConversionError> {
        let (a, b) = (bounded(a)?, bounded(b)?);
        let mut exact = Context::UNLIMITED;
        let (lo, hi) = a.mul_with(&b, &mut exact)?.into_bounds();
        if exact.status().intersects(Status::INEXACT) {
            return Err(ConversionError::Range);
        }
        if !lo.is_finite() || !hi.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.lo.len() == u64::MAX || self.hi.len() == u64::MAX {
            return Err(ConversionError::Range);
        }
        self.lo.push(&lo)?;
        self.hi.push(&hi)?;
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
        if self.lo.is_empty() {
            return Bounds::singleton(Decimal::ZERO)?.round_with(cx);
        }
        let lo = round_directed(&self.lo, Rounding::Floor, cx)?;
        let hi = round_directed(&self.hi, Rounding::Ceiling, cx)?;
        Bounds::new(lo, hi)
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
