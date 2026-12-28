//! Single-rounded exponentials and hyperbolic functions at fixed and runtime scales.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256, fused_sum,
};
use crate::{
    ConversionError, Rounding,
    bounded::{Value, Wide, power},
    elementary::integer_power,
    interchange::{ExpBase, Hyperbolic, fixed_exp_bounds, fixed_exp_m1_bounds},
};

/// Subtract one before destination rounding. The power endpoints
/// have 100 fractional mantissa digits and a possible sub-unit tail.
/// Expand that tail outwards before exact or guarded subtraction.
const fn adjust(mut v: Value, shifted: bool, upper: bool) -> Value {
    if !shifted {
        return v;
    }
    // Keep subtraction within the alignment kernel's exponent bounds.
    // Even a 154-digit mantissa at -3 billion leaves -1 plus a strictly
    // positive displacement below every grid. At +3 billion it overflows.
    if v.e.unsigned_abs() > 3_000_000_000 {
        v.e = if v.e < 0 {
            -3_000_000_000
        } else {
            3_000_000_000
        };
    }
    if v.tail && upper {
        v.m = v.m.wrapping_add(Wide::ONE);
    }
    v.tail = false;
    fused_sum(v, Value::new(true, Wide::ONE, 0), false)
}

/// Move the magnitude of an exact nonzero input by 10^(order-81),
/// preserving the side even at a decade boundary.
const fn beside(x: Value, order: i64, larger: bool) -> Value {
    let m = x.m.wrapping_mul(power((81 - (order - x.e)) as usize));
    let m = if larger {
        m.wrapping_add(Wide::ONE)
    } else {
        m.wrapping_sub(Wide::ONE)
    };
    Value::new(x.neg, m, order - 81)
}

/// A displacement from unit magnitude below every fitting grid.
const fn near_unit(neg: bool, larger: bool) -> Value {
    let one = power(80);
    let m = if larger {
        one.wrapping_add(Wide::ONE)
    } else {
        one.wrapping_sub(Wide::ONE)
    };
    Value::new(neg, m, -80)
}

/// Handle exact values and strict limits before division or reduction.
const fn hyperbolic(x: Value, op: Hyperbolic) -> (Value, Option<Value>) {
    if x.exact_zero() {
        let y = if matches!(op, Hyperbolic::Cosh) {
            Value::new(false, Wide::ONE, 0)
        } else {
            x
        };
        return (y, None);
    }
    let order = x.adjusted();
    if order <= -43 {
        // The odd functions differ from x by less than |x|^3.
        // The even function is strictly above one by less than x².
        let y = match op {
            Hyperbolic::Sinh => beside(x, order, true),
            Hyperbolic::Cosh => near_unit(false, true),
            Hyperbolic::Tanh => beside(x, order, false),
        };
        return (y, None);
    }
    if matches!(op, Hyperbolic::Tanh) && order >= 2 {
        // 0 < 1 - |tanh(x)| < 2 exp(-200).
        return (near_unit(x.neg, false), None);
    }
    if order >= 11 {
        let neg = x.neg && matches!(op, Hyperbolic::Sinh);
        return (Value::new(neg, Wide::ONE, 1 << 40), None);
    }
    let (a, b) = op.bounds(x);
    (a, Some(b))
}

/// Return one sufficient rounding input or an enclosure to project.
const fn exponential(mut x: Value, base: ExpBase, shifted: bool) -> (Value, Option<Value>) {
    if x.exact_zero() {
        return (
            if shifted {
                x
            } else {
                Value::new(false, Wide::ONE, 0)
            },
            None,
        );
    }
    let order = x.adjusted();
    if order >= 11 {
        // 2^(10^11) and its reciprocal lie far beyond any scale.
        let e = if x.neg { -(1 << 40) } else { 1 << 40 };
        return (
            adjust(Value::new(false, Wide::ONE, e), shifted, false),
            None,
        );
    }
    if shifted && matches!(base, ExpBase::Natural) && order <= -84 {
        // 0 < exp(x) - 1 - x < x² < 10^(order-81). Carry the
        // strict correction on a finer grid than every destination,
        // including just inside a negative power of ten.
        return (beside(x, order, !x.neg), None);
    }
    if shifted && order < -2 {
        let (a, b) = fixed_exp_m1_bounds(x, base);
        return (a, Some(b));
    }
    if order < -90 {
        // 0 < |b^x-1| < 3e-90. The witness stays strictly on that
        // side of 1, below half even a 10^-77 quantum. Finer fixed
        // scales cannot fit a value this close to 1.
        return (near_unit(false, !x.neg), None);
    }

    x.strip(77);
    if x.e >= 0 && !matches!(base, ExpBase::Natural) {
        // At most eleven integer digits, including trailing zeros.
        let n = x.m.as_limbs()[0] * 10u64.pow(x.e as u32);
        if matches!(base, ExpBase::Decimal) {
            let e = if x.neg { -(n as i64) } else { n as i64 };
            return (
                adjust(Value::new(false, Wide::ONE, e), shifted, false),
                None,
            );
        }
        let two = Value::new(false, Wide::ONE.wrapping_shl(1), 0);
        if n <= 512
            && let Some(v) = integer_power(&two.elementary(), n as u32, x.neg, false)
        {
            return (adjust(v, shifted, false), None);
        }
    }

    // For nonzero rational x, exp(x) is transcendental.
    // Noninteger decimal powers of 2 and 10 are irrational. Remaining
    // integer powers of two have too many digits for a rounding tie,
    // even after the optional subtraction.
    let (a, b) = fixed_exp_bounds(x, base);
    (adjust(a, shifted, false), Some(adjust(b, shifted, true)))
}

/// Compare full representations including stored scales.
const fn agree(a: Value, b: Value) -> bool {
    a.neg == b.neg && a.e == b.e && a.m.const_eq(&b.m)
}

/// Compact coefficients widen before entering the common workspace.
macro_rules! exponentials {
    ($($wide:ident)?) => {
        /// Round the hyperbolic sine once at the destination.
        /// Either sign of zero retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_sinh(self, mode: Rounding) -> Result<Self, ConversionError> {
            Self::fit_exponential(hyperbolic(self.fields()$(.$wide())?, Hyperbolic::Sinh), mode)
        }

        /// Round the hyperbolic cosine once at the destination.
        /// Both zero signs give one rounded to the destination.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_cosh(self, mode: Rounding) -> Result<Self, ConversionError> {
            Self::fit_exponential(hyperbolic(self.fields()$(.$wide())?, Hyperbolic::Cosh), mode)
        }

        /// Round the hyperbolic tangent once at the destination.
        /// Either sign of zero retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_tanh(self, mode: Rounding) -> Result<Self, ConversionError> {
            Self::fit_exponential(hyperbolic(self.fields()$(.$wide())?, Hyperbolic::Tanh), mode)
        }

        /// Round e raised to this power once at the destination.
        /// Either sign of zero gives one, rounded to the destination.
        /// An inexact runtime result uses the finest fitting scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(ExpBase::Natural, false, mode)
        }

        /// Round exp(x) − 1 once, retaining small increments near zero.
        /// Either sign of zero retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp_m1(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(ExpBase::Natural, true, mode)
        }

        /// Round ten raised to this power once at the destination.
        /// For integer exponents the preferred coefficient is one.
        /// An inexact runtime result uses the finest fitting scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp10(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(ExpBase::Decimal, false, mode)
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
            self.checked_exponential(ExpBase::Binary, false, mode)
        }

        /// Round 10^x − 1 once, retaining small increments near zero.
        /// Either sign of zero retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp10m1(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(ExpBase::Decimal, true, mode)
        }

        /// Round 2^x − 1 once, retaining small increments near zero.
        /// Either sign of zero retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. If the fixed
        /// workspace cannot decide rounding, returns [`ConversionError::Inexact`].
        pub const fn checked_exp2m1(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.checked_exponential(ExpBase::Binary, true, mode)
        }

        /// Enclose and project an exponential in the selected base.
        const fn checked_exponential(
            self,
            base: ExpBase,
            shifted: bool,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            Self::fit_exponential(exponential(self.fields()$(.$wide())?, base, shifted), mode)
        }

        /// An overflow at just one endpoint leaves the result unresolved.
        const fn fit_exponential(
            (a, b): (Value, Option<Value>),
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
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
