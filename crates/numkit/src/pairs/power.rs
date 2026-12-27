//! Real power rules for dual scalars.

#[cfg(feature = "alloc")]
use crate::Rational;
use crate::{
    ConversionError, DecimalArithmetic, DecimalConvert, DecimalExp, DecimalFloat, Dual, Fixed64,
    PairScalar, Rounding,
};

/// Keep the decimal exponent separate while assembling the derivative.
/// The bounded mantissa has magnitude below 100. Decimal uses its own range.
fn split<T: PairScalar>(value: &T) -> (T, i32) {
    let e = T::pair_exponent(value, value);
    (value.clone().pair_scale(-e), e)
}

impl<T: PairScalar + DecimalArithmetic + DecimalExp + DecimalFloat + DecimalConvert> Dual<T> {
    /// Raise a decimal float to an integer power, with derivative
    /// `n x^(n−1) x′`. The scalar power receives the full integer exponent,
    /// even when the derivative's factor `n` rounds at scalar precision.
    ///
    /// Negative bases are valid. At zero the slope is the seed for a
    /// first power, zero for larger positive powers and NaN otherwise.
    /// The scalar rules give NaN for `0^0`.
    ///
    /// # Errors
    ///
    /// Propagates scalar arithmetic and conversion errors. Nonfinite inputs
    /// give a NaN slope and the ordinary scalar power as the value.
    pub fn try_powi(&self, n: i32) -> Result<Self, ConversionError> {
        let value = self.value.try_powi(n)?;
        let y = T::try_from_rounded(&Fixed64::<0>::from_raw(i64::from(n)), Rounding::HalfEven)?;
        self.power_result(&Self::constant(y), value, Some(n))
    }

    /// Raise `x` to a dual exponent `y`. For positive bases the slope is
    /// `x^y (y x′ / x + ln(x) y′)`. A negative base requires an integer
    /// exponent with zero seed for a real derivative. A varying exponent
    /// at a negative base gives a NaN slope even at an integer.
    ///
    /// At zero and a positive exponent, the exponent contribution vanishes.
    /// The base uses the right derivative. A nonzero base seed gives signed
    /// infinity for exponents between zero and one. A zero seed on the base
    /// keeps the function constant there. Nonpositive powers at zero and
    /// nonfinite inputs give a NaN slope. The value follows the scalar power.
    ///
    /// The derivative rounds in stages at scalar precision. Near cancellation
    /// its relative error may be large.
    ///
    /// ```
    /// use numkit::{ConversionError, Dual, d64, dec};
    /// let x = Dual::variable(dec!(-2 as d64));
    /// let y = x.try_powi(3)?;
    /// assert_eq!(y.value, dec!(-8 as d64));
    /// assert_eq!(y.derivative, dec!(12 as d64));
    /// let t = Dual::variable(dec!(2 as d64));
    /// assert_eq!(t.try_pow(&t)?.value, dec!(4 as d64));
    /// # Ok::<(), ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates scalar power, logarithm and arithmetic errors.
    pub fn try_pow(&self, exponent: &Self) -> Result<Self, ConversionError> {
        let value = self.value.try_pow(&exponent.value)?;
        self.power_result(exponent, value, None)
    }

    /// Handle singular inputs before using any division or logarithm.
    fn power_result(
        &self,
        exponent: &Self,
        value: T,
        integer: Option<i32>,
    ) -> Result<Self, ConversionError> {
        let (x, dx) = (&self.value, &self.derivative);
        let (y, dy) = (&exponent.value, &exponent.derivative);
        let slope = if value.is_nan() {
            value.clone()
        } else if !x.is_finite()
            || !y.is_finite()
            || !dx.is_finite()
            || !dy.is_finite()
            || (x.is_zero() && y <= &T::PAIR_ZERO)
            || (x < &T::PAIR_ZERO && !dy.is_zero())
        {
            T::PAIR_ZERO.try_div(&T::PAIR_ZERO)?
        } else if x.is_zero() {
            if y == &T::PAIR_ONE {
                dx.clone()
            } else if y < &T::PAIR_ONE && !dx.is_zero() {
                dx.try_div(&T::PAIR_ZERO)?
            } else {
                // At negative zero, an even positive power has slope −0
                // for a positive seed. Use the scalar power's exact parity.
                let sign = y.is_integer() && x.is_sign_negative() != value.is_sign_negative();
                let zero = if sign {
                    T::PAIR_ZERO.try_neg()?
                } else {
                    T::PAIR_ZERO
                };
                zero.try_mul(dx)?
            }
        } else if y == &T::PAIR_ONE && dy.is_zero() {
            dx.clone()
        } else {
            self.power_slope(exponent, &value, integer)?
        };
        Ok(Self::new(value, slope))
    }

    /// Evaluate (y x′ + x ln(x) y′) before dividing by x. A constant
    /// exponent skips the logarithm, including for negative bases.
    fn power_slope(
        &self,
        exponent: &Self,
        value: &T,
        integer: Option<i32>,
    ) -> Result<T, ConversionError> {
        let (x, ex) = split(&self.value);
        let (dx, edx) = split(&self.derivative);
        let (y, ey) = split(&exponent.value);
        let left = ey + edx;
        let (direction, e) = if exponent.derivative.is_zero() || self.value == T::PAIR_ONE {
            (y.try_mul(&dx)?, left)
        } else {
            let (dy, edy) = split(&exponent.derivative);
            let log = self.value.try_ln()?;
            // Bound the leading places before multiplication. In particular,
            // do not ask Decimal's exact sum to span a huge exponent gap
            // when the smaller term is far below the working precision.
            let a = exponent.value.adjusted() + self.derivative.adjusted();
            let b = self.value.adjusted() + log.adjusted() + exponent.derivative.adjusted();
            let limit = 3 - T::PAIR_ONE.next_down().exponent();
            if dx.is_zero() || y.is_zero() || b - a > limit {
                // Cancel x symbolically to avoid two extra roundings.
                let (power, ep) = self.power_factor(&exponent.value, value, integer)?;
                return Ok(power.try_mul(&dy)?.try_mul(&log)?.pair_scale(ep + edy));
            }
            if a - b > limit {
                (y.try_mul(&dx)?, left)
            } else {
                let factor = x.try_mul(&log)?;
                let right = ex + edy;
                let e = left.max(right);
                let d = T::sum_products(
                    &y,
                    &dx.pair_scale(left - e),
                    &factor,
                    &dy.pair_scale(right - e),
                );
                (d, e)
            }
        };
        if direction.is_zero() {
            return Ok(direction);
        }
        let (power, ep) = self.power_factor(&exponent.value, value, integer)?;
        Ok(power
            .try_mul(&direction)?
            .try_div(&x)?
            .pair_scale(ep + e - ex))
    }

    /// A zero, subnormal or infinite value can still have a normal slope.
    /// Recover a scaled power from four smaller powers before applying the
    /// seed. The greatest normalized exponent fits comfortably in i32.
    fn power_factor(
        &self,
        y: &T,
        value: &T,
        integer: Option<i32>,
    ) -> Result<(T, i32), ConversionError> {
        if value.is_finite() && !value.is_zero() {
            let min_normal =
                T::PAIR_ZERO.next_up().adjusted() - T::PAIR_ONE.next_down().exponent() - 1;
            if value.adjusted() >= min_normal {
                return Ok(split(value));
            }
        }
        if let Some(n) = integer {
            // n = 4q + r. Avoid n-1 and negation, even at i32::MIN.
            let r = n % 4;
            let (a, ea) = split(&self.value.try_powi(n / 4)?);
            let (x, ex) = split(&self.value);
            let square = a.try_mul(&a)?;
            let m = square.try_mul(&square)?.try_mul(&x.try_powi(r)?)?;
            return Ok((m, 4 * ea + r * ex));
        }
        let x = self.value.try_abs()?;
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        let quarter = y.try_div(&two.try_add(&two)?)?;
        if !quarter.is_finite() {
            return Ok(split(value));
        }
        // Preserve the exponent when y/4 rounded at scalar precision.
        let three = two.try_add(&T::PAIR_ONE)?;
        let tail = three.try_neg()?.try_mul_add(&quarter, y)?;
        let (a, ea) = split(&x.try_pow(&quarter)?);
        let (b, eb) = if tail == quarter {
            (a.clone(), ea)
        } else {
            split(&x.try_pow(&tail)?)
        };
        let m = a.try_mul(&a)?.try_mul(&a)?.try_mul(&b)?;
        Ok((m.try_copy_sign(value)?, 3 * ea + eb))
    }
}

#[cfg(feature = "alloc")]
impl Dual<Rational> {
    /// Raise to an integer power with an exact rational derivative.
    /// As for [`Rational::checked_powi`], a zeroth power is the constant one.
    ///
    /// # Errors
    ///
    /// Propagates the scalar power's size limit and rejects negative powers of zero.
    pub fn checked_powi(&self, n: i32) -> Result<Self, ConversionError> {
        let value = self.value.checked_powi(n)?;
        let slope = if n == 1 {
            self.derivative.clone()
        } else if n == 0 || self.value == Rational::ZERO || self.derivative == Rational::ZERO {
            Rational::ZERO
        } else {
            value.checked_div(&self.value)?
                * Rational::from_integer(i128::from(n))
                * &self.derivative
        };
        Ok(Self::new(value, slope))
    }
}
