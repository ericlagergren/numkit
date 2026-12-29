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
        let y = match x.try_sqrt_round(self.rounding) {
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
        let (Some(input), Some(root)) = (fields(&x), fields(&y)) else {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Inexact);
        };
        // The exact square fits 512 bits, even if it cannot be represented
        // at y's scale. Comparing exponents also detects discarded zeros:
        // 2*e_y > e_x exactly when e_y > floor(e_x/2).
        self.raise(flags(input, product(root, root)));
        Ok(y)
    }
}
