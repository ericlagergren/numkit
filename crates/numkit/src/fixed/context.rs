//! Allocation-free context operations on signed fixed-point formats.

use super::{products::product, scaled::conditions::flags};
use crate::{
    ConversionError, DecimalFixed, InterchangeContext, Status, bounded::Value,
    traits::number::extended,
};

/// All signed fixed-point formats supply either compact or wide fields.
fn fields(x: &impl DecimalFixed) -> Option<Value> {
    x.bounded().map(|v| v.wide()).or_else(|| extended(x))
}

impl InterchangeContext {
    /// Round a fixed-point square root using the context's direction.
    /// The result has the same type as the input. Runtime formats
    /// retain the quantum chosen by [`DecimalFixed::try_sqrt_round`].
    ///
    /// A change in value raises [`Status::INEXACT`] and [`Status::ROUNDED`].
    /// An exact nonzero root at a coarser scale than the preferred
    /// ceil(input scale / 2) raises only [`Status::ROUNDED`]. The flags
    /// accumulate even when trapped. See [`Self::check`].
    ///
    /// # Errors
    ///
    /// Negative nonzero inputs give [`ConversionError::NonFinite`] and
    /// [`Status::INVALID_OPERATION`]. A rounded result outside the format
    /// gives [`ConversionError::Range`] and [`Status::OVERFLOW`]. Failure
    /// to establish rounding gives [`ConversionError::Inexact`] and
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Fixed64, InterchangeContext, Rounding, Status};
    /// let mut c = InterchangeContext::new(Rounding::Ceiling);
    /// let x = Fixed64::<2>::from_raw(200);
    /// assert_eq!(c.fixed_sqrt(x)?.raw(), 142);
    /// assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_sqrt<T: DecimalFixed>(&mut self, x: T) -> Result<T, ConversionError> {
        // 2*e_y > e_x exactly when e_y > floor(e_x/2), so comparing
        // the exact square also detects discarded trailing zeros.
        self.fixed_result(x.try_sqrt_round(self.rounding), |y| {
            Some((fields(&x)?, product(y, y)))
        })
    }

    /// Multiply two signed fixed-point values in the context's direction.
    /// Compare the returned value with the exact product. If only zeros
    /// were discarded relative to the sum of input scales, a nonzero
    /// result raises [`Status::ROUNDED`] alone. A numerical change raises
    /// [`Status::INEXACT`] and [`Status::ROUNDED`].
    ///
    /// # Errors
    ///
    /// Preserve errors from [`DecimalFixed::try_mul_round`]. A result
    /// outside the format gives [`ConversionError::Range`] and
    /// [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed64, InterchangeContext, Rounding, Status};
    /// let mut c = InterchangeContext::new(Rounding::Ceiling);
    /// let x = Fixed64::<2>::from_raw(125);
    /// assert_eq!(c.fixed_mul(x, x)?.raw(), 157);
    /// assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_mul<T: DecimalFixed>(&mut self, x: T, y: T) -> Result<T, ConversionError> {
        self.fixed_result(x.try_mul_round(&y, self.rounding), |z| {
            Some((product(fields(&x)?, fields(&y)?), z))
        })
    }

    /// Divide two signed fixed-point values in the context's direction.
    /// The preferred scale is the dividend scale minus the divisor
    /// scale. Rounding flags follow [`Self::fixed_mul`].
    ///
    /// # Errors
    ///
    /// Preserve errors from [`DecimalFixed::try_div_round`]. A zero
    /// divisor gives [`ConversionError::DivisionByZero`]. It raises
    /// [`Status::DIVISION_BY_ZERO`] for a nonzero numerator, or
    /// [`Status::DIVISION_UNDEFINED`] and [`Status::INVALID_OPERATION`]
    /// for 0/0. A result outside the format gives
    /// [`ConversionError::Range`] and [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{InterchangeContext, Scaled128, Status};
    /// let mut c = InterchangeContext::default();
    /// let share = c.fixed_div(Scaled128::new(1, 0), Scaled128::new(8, 0))?;
    /// assert_eq!((share.coefficient(), share.scale()), (125, 3));
    /// assert_eq!(c.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_div<T: DecimalFixed>(&mut self, x: T, y: T) -> Result<T, ConversionError> {
        if x.is_zero() && y.is_zero() {
            self.raise(Status::DIVISION_UNDEFINED | Status::INVALID_OPERATION);
            return Err(ConversionError::DivisionByZero);
        }
        // x/y = z exactly when x = z*y. The same transformation
        // compares the returned exponent to the preferred exponent.
        self.fixed_result(x.try_div_round(&y, self.rounding), |z| {
            Some((fields(&x)?, product(z, fields(&y)?)))
        })
    }

    /// Compare exact terms using up to eight limbs, without rounding
    /// either term to the destination scale or coefficient width.
    fn fixed_result<T: DecimalFixed>(
        &mut self,
        result: Result<T, ConversionError>,
        terms: impl FnOnce(Value) -> Option<(Value, Value)>,
    ) -> Result<T, ConversionError> {
        let value = match result {
            Ok(y) => y,
            Err(error) => {
                self.raise(match error {
                    ConversionError::Range => Status::OVERFLOW,
                    ConversionError::NonFinite | ConversionError::Invalid => {
                        Status::INVALID_OPERATION
                    }
                    ConversionError::DivisionByZero => Status::DIVISION_BY_ZERO,
                    ConversionError::Inexact => Status::INSUFFICIENT_STORAGE,
                });
                return Err(error);
            }
        };
        let Some((exact, actual)) = fields(&value).and_then(terms) else {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Inexact);
        };
        self.raise(flags(exact, actual));
        Ok(value)
    }
}
