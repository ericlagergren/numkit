//! Single-rounded powers of two and ten on fixed and runtime scales.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256,
};
use crate::{
    ConversionError, Rounding,
    bounded::{Value, Wide, power},
    elementary::integer_power,
    interchange::fixed_exp_bounds,
};

/// Return one sufficient rounding input or an enclosure to project.
const fn exponential(mut x: Value, decimal: bool) -> (Value, Option<Value>) {
    if x.exact_zero() {
        return (Value::new(false, Wide::ONE, 0), None);
    }
    let order = x.adjusted();
    if order >= 11 {
        // 2^(10^11) and its reciprocal lie far beyond any scale.
        let e = if x.neg { -(1 << 40) } else { 1 << 40 };
        return (Value::new(false, Wide::ONE, e), None);
    }
    if order < -90 {
        // 0 < |b^x-1| < 3e-90. The witness stays strictly on that
        // side of 1, below half even a 10^-77 quantum. Finer fixed
        // scales cannot fit a value this close to 1.
        let one = power(80);
        let m = if x.neg {
            one.wrapping_sub(Wide::ONE)
        } else {
            one.wrapping_add(Wide::ONE)
        };
        return (Value::new(false, m, -80), None);
    }

    x.strip(77);
    if x.e >= 0 {
        // At most eleven integer digits, including trailing zeros.
        let n = x.m.as_limbs()[0] * 10u64.pow(x.e as u32);
        if decimal {
            let e = if x.neg { -(n as i64) } else { n as i64 };
            return (Value::new(false, Wide::ONE, e), None);
        }
        let two = Value::new(false, Wide::ONE.wrapping_shl(1), 0);
        if n <= 512
            && let Some(v) = integer_power(&two.elementary(), n as u32, x.neg, false)
        {
            return (v, None);
        }
    }

    // Noninteger decimal powers of 2 and 10 are irrational. Remaining
    // integer powers of two have too many digits for a rounding tie.
    let (a, b) = fixed_exp_bounds(x, decimal);
    (a, Some(b))
}

/// Compare full representations including stored scales.
const fn agree(a: Value, b: Value) -> bool {
    a.neg == b.neg && a.e == b.e && a.m.const_eq(&b.m)
}

/// Compact coefficients widen before entering the common workspace.
macro_rules! exponentials {
    ($($wide:ident)?) => {
        /// Round ten raised to this power once at the destination.
        /// For integer exponents the preferred coefficient is one.
        /// An inexact runtime result uses the finest fitting scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp10(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(true, mode)
        }

        /// Round two raised to this power once at the destination.
        /// Exact integer powers use their terminating decimal
        /// coefficient. An inexact runtime result uses the finest
        /// fitting scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp2(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(false, mode)
        }

        /// An overflow at just one endpoint leaves the result unresolved.
        const fn checked_exponential(
            self,
            decimal: bool,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            let (a, b) = exponential(self.fields()$(.$wide())?, decimal);
            let lo = Self::fit(a, Some(mode));
            let Some(b) = b else {
                return lo;
            };
            match (lo, Self::fit(b, Some(mode))) {
                (Ok(l), Ok(h)) if agree(l.fields()$(.$wide())?, h.fields()$(.$wide())?) => Ok(l),
                (Err(ConversionError::Range), Err(ConversionError::Range)) => {
                    Err(ConversionError::Range)
                }
                _ => Err(ConversionError::Inexact),
            }
        }
    };
}

impl<const S: i16> Fixed32<S> {
    exponentials!(wide);
}
impl<const S: i16> Fixed64<S> {
    exponentials!(wide);
}
impl<const S: i16> Fixed96<S> {
    exponentials!(wide);
}
impl<const S: i16> Fixed128<S> {
    exponentials!(wide);
}
impl<const S: i16> Fixed256<S> {
    exponentials!();
}
impl<const P: i16, const S: i16> Numeric<P, S>
where
    (): NumericPrecision<P>,
{
    exponentials!();
}
impl Scaled96 {
    exponentials!(wide);
}
impl Scaled128 {
    exponentials!(wide);
}
impl Scaled256 {
    exponentials!();
}
impl Compact64 {
    exponentials!(wide);
}
impl DotNetDecimal {
    exponentials!(wide);
}
