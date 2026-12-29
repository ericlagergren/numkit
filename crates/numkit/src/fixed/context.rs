//! Allocation-free context operations on signed fixed-point formats.

use super::{fused_sum, products::product, scaled::conditions::flags};
use crate::{
    ConversionError, DecimalFixed, InterchangeContext, Status,
    bounded::Value,
    traits::{capabilities::FixedInput, number::extended},
};

/// All signed fixed-point formats supply either compact or wide fields.
fn fields(x: &impl DecimalFixed) -> Option<Value> {
    x.bounded().map(|v| v.wide()).or_else(|| extended(x))
}

/// Keep the full product and the sum of the two input exponents.
fn exact_product<T: DecimalFixed>(x: &T, y: &T) -> Option<Value> {
    Some(product(fields(x)?, fields(y)?))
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
            Some(flags(fields(&x)?, product(y, y)))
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
            Some(flags(product(fields(&x)?, fields(&y)?), z))
        })
    }

    /// Compute `x * y + z`, rounding once after signed cancellation.
    /// Runtime formats prefer the finer of the product and addend scales.
    /// An exact nonzero result at a coarser scale raises [`Status::ROUNDED`].
    /// A numerical change also raises [`Status::INEXACT`]. Exact zero
    /// raises neither condition.
    ///
    /// # Errors
    ///
    /// A final result outside the format gives [`ConversionError::Range`]
    /// and [`Status::OVERFLOW`]. The product may exceed that range.
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Fixed32::<2>::from_raw(125);
    /// let y = Fixed32::<2>::from_raw(50);
    /// let z = Fixed32::<2>::from_raw(1);
    /// // 1.25 × 0.50 + 0.01 = 0.635, which rounds to 0.64.
    /// assert_eq!(c.fixed_fma(x, y, z)?.raw(), 64);
    /// assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_fma<T: DecimalFixed>(&mut self, x: T, y: T, z: T) -> Result<T, ConversionError> {
        self.fixed_fused(exact_product(&x, &y), fields(&z), false)
    }

    /// Compute `x * y + z * w` with one rounding. The preferred scale
    /// is the finer of the two product scales, even for zero products.
    /// Rounding conditions follow [`Self::fixed_fma`].
    ///
    /// # Errors
    ///
    /// Only an unrepresentable final result gives [`ConversionError::Range`]
    /// and [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Fixed32::<2>::from_raw(5);
    /// let y = Fixed32::<2>::from_raw(10);
    /// // Each product is half a cent. The sum is exactly one cent.
    /// assert_eq!(c.fixed_mul_add_mul(x, y, x, y)?.raw(), 1);
    /// assert_eq!(c.status(), Status::ROUNDED);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_mul_add_mul<T: DecimalFixed>(
        &mut self,
        x: T,
        y: T,
        z: T,
        w: T,
    ) -> Result<T, ConversionError> {
        self.fixed_fused(exact_product(&x, &y), exact_product(&z, &w), false)
    }

    /// Compute `x * y - z * w` with one rounding. Scale and conditions
    /// follow [`Self::fixed_mul_add_mul`].
    ///
    /// # Errors
    ///
    /// Only an unrepresentable final result gives [`ConversionError::Range`]
    /// and [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Fixed32::<0>::MIN;
    /// // Neither product fits the format.
    /// assert_eq!(c.fixed_mul_sub_mul(x, x, x, x)?.raw(), 0);
    /// assert_eq!(c.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_mul_sub_mul<T: DecimalFixed>(
        &mut self,
        x: T,
        y: T,
        z: T,
        w: T,
    ) -> Result<T, ConversionError> {
        self.fixed_fused(exact_product(&x, &y), exact_product(&z, &w), true)
    }

    /// Combine two signed terms before fitting and reporting conditions.
    fn fixed_fused<T: DecimalFixed>(
        &mut self,
        left: Option<Value>,
        right: Option<Value>,
        subtract: bool,
    ) -> Result<T, ConversionError> {
        let (Some(p), Some(mut q)) = (left, right) else {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Inexact);
        };
        q.neg ^= subtract;
        let sum = fused_sum(p, q, matches!(self.rounding, crate::Rounding::Floor));
        self.fixed_sum_result(sum, p.e.min(q.e))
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
            Some(flags(fields(&x)?, product(z, fields(&y)?)))
        })
    }

    /// Compute `x * factor / divisor` with one rounding. Runtime formats
    /// prefer the sum of the factor scales minus the divisor scale.
    /// Rounding conditions follow [`Self::fixed_div`].
    ///
    /// # Errors
    ///
    /// A zero divisor gives [`ConversionError::DivisionByZero`] with
    /// the conditions of [`Self::fixed_div`]. An unrepresentable final
    /// quotient gives [`ConversionError::Range`] and [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Fixed32::<2>::MAX;
    /// let two = Fixed32::<2>::from_raw(200);
    /// // The intermediate product exceeds the format's range.
    /// assert_eq!(c.fixed_mul_div(x, two, two)?, x);
    /// assert_eq!(c.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_mul_div<T: DecimalFixed>(
        &mut self,
        x: T,
        factor: T,
        divisor: T,
    ) -> Result<T, ConversionError> {
        let (Some(n), Some(d)) = (exact_product(&x, &factor), fields(&divisor)) else {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Inexact);
        };
        if d.exact_zero() {
            self.raise(if n.exact_zero() {
                Status::DIVISION_UNDEFINED | Status::INVALID_OPERATION
            } else {
                Status::DIVISION_BY_ZERO
            });
            return Err(ConversionError::DivisionByZero);
        }
        // A signed 256-bit destination stores at most 77 digits. Generate
        // at least one guard digit when the quotient is inexact.
        let q = Value::guarded_quotient(n, d, 77);
        let scale = d.e - n.e;
        let result = T::fit_fixed_quotient(FixedInput(q), scale, self.rounding);
        // Compare x * factor and z * divisor, both exact even if neither
        // product could be stored in the destination.
        self.fixed_result(result, |z| Some(flags(n, product(z, d))))
    }

    /// Exact remainder for a quotient truncated toward zero. The result
    /// uses the finer input scale and the dividend's sign, even when the
    /// quotient would overflow. The rounding mode has no effect.
    ///
    /// # Errors
    ///
    /// A zero divisor gives [`ConversionError::DivisionByZero`] and
    /// raises [`Status::INVALID_OPERATION`]. A zero dividend in this
    /// case also raises [`Status::DIVISION_UNDEFINED`].
    ///
    /// ```
    /// use numkit::{InterchangeContext, Scaled128, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Scaled128::new(-1025, 2);
    /// let y = Scaled128::new(3, 0);
    /// let r = c.fixed_rem(x, y)?;
    /// assert_eq!((r.coefficient(), r.scale()), (-125, 2));
    /// assert_eq!(c.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_rem<T: DecimalFixed>(&mut self, x: T, y: T) -> Result<T, ConversionError> {
        let result = x.try_rem(&y);
        if matches!(result, Err(ConversionError::DivisionByZero)) {
            // Match the interchange remainder conditions for a zero divisor.
            self.raise(if x.is_zero() {
                Status::INVALID_OPERATION | Status::DIVISION_UNDEFINED
            } else {
                Status::INVALID_OPERATION
            });
        }
        result
    }

    /// Multiply by `10^power`, rounding only at the destination. A runtime
    /// scale prefers the input scale minus `power`. Removing only zeros
    /// from a nonzero coefficient raises [`Status::ROUNDED`]. A numerical
    /// change also raises [`Status::INEXACT`].
    ///
    /// # Errors
    ///
    /// A result outside the format gives [`ConversionError::Range`] and
    /// [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Fixed32::<2>::from_raw(125);
    /// assert_eq!(c.fixed_scaleb(x, -1)?.raw(), 12);
    /// assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_scaleb<T: DecimalFixed>(
        &mut self,
        x: T,
        power: i32,
    ) -> Result<T, ConversionError> {
        self.fixed_result(x.try_scaleb(power, self.rounding), |z| {
            let mut exact = fields(&x)?;
            exact.e += i64::from(power);
            Some(flags(exact, z))
        })
    }

    /// Round to `scale` decimal places following [`crate::Round::try_quantize`].
    /// A declared-scale type retains its storage scale. Discarding places
    /// from a nonzero input raises [`Status::ROUNDED`] even if storage
    /// restores the zeros. A numerical change also raises [`Status::INEXACT`].
    ///
    /// # Errors
    ///
    /// A rejected scale gives [`ConversionError::Range`] and
    /// [`Status::INVALID_OPERATION`]. An unrepresentable coefficient
    /// gives [`ConversionError::Range`] and [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let x = Fixed32::<2>::from_raw(120);
    /// assert_eq!(c.fixed_quantize(x, 1)?, x);
    /// assert_eq!(c.status(), Status::ROUNDED);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_quantize<T: DecimalFixed>(
        &mut self,
        x: T,
        scale: i64,
    ) -> Result<T, ConversionError> {
        let result = x.try_quantize(scale, self.rounding);
        // On a range error, zero distinguishes a rejected scale from an
        // oversized coefficient without replicating each format's limits.
        if matches!(result, Err(ConversionError::Range))
            && x.try_sub(&x)
                .is_ok_and(|zero| zero.try_quantize(scale, self.rounding).is_err())
        {
            self.raise(Status::INVALID_OPERATION);
            return result;
        }
        self.fixed_result(result, |z| {
            let mut status = flags(fields(&x)?, z);
            if !x.is_zero() && scale < i64::from(x.scale()) {
                status |= Status::ROUNDED;
            }
            Some(status)
        })
    }

    /// Round to a whole number. Preserve an already nonpositive scale.
    /// Conditions follow [`Self::fixed_quantize`].
    ///
    /// # Errors
    ///
    /// An unrepresentable integer gives [`ConversionError::Range`] and
    /// [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{InterchangeContext, Scaled128, Status};
    /// let mut c = InterchangeContext::default();
    /// let z = c.fixed_round_to_int(Scaled128::new(-25, 1))?;
    /// assert_eq!((z.coefficient(), z.scale()), (-2, 0));
    /// assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_round_to_int<T: DecimalFixed>(&mut self, x: T) -> Result<T, ConversionError> {
        if x.scale() <= 0 {
            return Ok(x);
        }
        self.fixed_quantize(x, 0)
    }

    /// Add signed fixed-point values, rounding once in the context's
    /// direction. Runtime formats prefer the finer of the input scales.
    /// A nonzero exact value at a coarser scale raises [`Status::ROUNDED`].
    /// A numerical change raises both [`Status::INEXACT`] and
    /// [`Status::ROUNDED`]. Exact zero is positive and quiet.
    ///
    /// # Errors
    ///
    /// An unrepresentable result gives [`ConversionError::Range`] and
    /// [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{InterchangeContext, Scaled128, Status};
    /// let mut c = InterchangeContext::default();
    /// let sum = c.fixed_add(Scaled128::new(125, 2), Scaled128::new(2, 1))?;
    /// assert_eq!((sum.coefficient(), sum.scale()), (145, 2));
    /// assert_eq!(c.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_add<T: DecimalFixed>(&mut self, x: T, y: T) -> Result<T, ConversionError> {
        self.fixed_sum(x, y, false)
    }

    /// Subtract signed fixed-point values, including a minimum coefficient
    /// on the right. Scale and rounding conditions follow [`Self::fixed_add`].
    ///
    /// # Errors
    ///
    /// An unrepresentable result gives [`ConversionError::Range`] and
    /// [`Status::OVERFLOW`].
    ///
    /// ```
    /// use numkit::{Fixed32, InterchangeContext, Status};
    /// let mut c = InterchangeContext::default();
    /// let min = Fixed32::<2>::MIN;
    /// assert_eq!(c.fixed_sub(min, min)?, Fixed32::ZERO);
    /// assert_eq!(c.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn fixed_sub<T: DecimalFixed>(&mut self, x: T, y: T) -> Result<T, ConversionError> {
        self.fixed_sum(x, y, true)
    }

    /// An 81-position window covers both 77-digit coefficients whenever
    /// cancellation can remove more than one leading digit. A tail implies
    /// at least 80 retained digits, so no destination can store it exactly.
    fn fixed_sum<T: DecimalFixed>(
        &mut self,
        x: T,
        y: T,
        subtract: bool,
    ) -> Result<T, ConversionError> {
        let (Some(a), Some(mut b)) = (fields(&x), fields(&y)) else {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Inexact);
        };
        b.neg ^= subtract;
        let mut sum = a.sum(b, false);
        // Match DotNetDecimal even for two negative zeros.
        if sum.exact_zero() {
            sum.neg = false;
        }
        self.fixed_sum_result(sum, a.e.min(b.e))
    }

    /// Both alignment windows leave more than 77 retained digits if a
    /// nonzero tail remains. An exact coarsening can also precede fitting.
    fn fixed_sum_result<T: DecimalFixed>(
        &mut self,
        sum: Value,
        preferred: i64,
    ) -> Result<T, ConversionError> {
        self.fixed_result(T::fit_fixed(FixedInput(sum), self.rounding), |z| {
            if sum.tail {
                return Some(Status::INEXACT | Status::ROUNDED);
            }
            // The alignment window may have discarded only zeros.
            let mut status = flags(sum, z);
            if !z.exact_zero() && z.e > preferred {
                status |= Status::ROUNDED;
            }
            Some(status)
        })
    }

    /// Record checked failures or compare the stored result to the
    /// intermediate before rounding to the destination.
    fn fixed_result<T: DecimalFixed>(
        &mut self,
        result: Result<T, ConversionError>,
        conditions: impl FnOnce(Value) -> Option<Status>,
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
        let Some(status) = fields(&value).and_then(conditions) else {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Inexact);
        };
        self.raise(status);
        Ok(value)
    }
}
