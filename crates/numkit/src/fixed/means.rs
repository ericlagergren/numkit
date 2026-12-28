//! One final destination rounding of pairwise means.
//! All operands are nonnegative and have at most 77 coefficient digits.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256, products,
};
use crate::{
    ConversionError, Rounding,
    bounded::{Value, Wide, digits, div_small, power},
    elementary::{
        arith::{div_rem, extend, narrow, product},
        ten,
    },
};

mod agm;

/// Operation sharing the nonnegative pair domain.
enum Mean {
    /// Square root of the exact product.
    Geometric,
    /// Twice the product divided by the sum.
    Harmonic,
    /// Common limit of arithmetic and geometric iteration.
    ArithmeticGeometric,
}

/// Divide twice the coefficient product by the aligned sum. Equal
/// scales have a divisor below 2^256 and need no wider alignment.
const fn harmonic(a: Value, b: Value, ab: Value) -> Value {
    let twice = ab.m.wrapping_add(ab.m);
    if a.e == b.e {
        let n = Value::new(false, twice, ab.e);
        let d = Value::new(false, a.m.wrapping_add(b.m), a.e);
        return Value::guarded_quotient(n, d, 77);
    }

    let gap = b.adjusted() - a.adjusted();
    if gap.abs() >= 80 {
        // With 79 digits in M = 2x/U, the loss from twice the smaller
        // operand is M x/(x+y) < M 10^(1-|gap|) < 1 in units of U.
        // Even a power of ten retains at least 78 digits after decrement.
        let x = if gap > 0 { a } else { b };
        let double = x.m.wrapping_add(x.m);
        let shift = 79 - digits(double);
        let m = double.wrapping_mul(power(shift as usize));
        return Value {
            neg: false,
            m: m.wrapping_sub(Wide::ONE),
            e: x.e - shift,
            tail: true,
        };
    }

    // One aligned coefficient has w digits, the sum w or w+1.
    // w ≤ 77+79 = 156, so the dividend needs at most 235 digits
    // and the quotient has 78 to 80 digits before stripping padding.
    let fine = if a.e < b.e { a.e } else { b.e };
    let high = if gap > 0 { b.adjusted() } else { a.adjusted() };
    let width = high - fine + 1;
    let shift = width + 79 - digits(twice);
    let left = product(extend(a.m), ten(a.e - fine));
    let right = product(extend(b.m), ten(b.e - fine));
    let dividend = product(extend(twice), ten(shift));
    let (q, rem) = div_rem(dividend, left.wrapping_add(right));
    let mut m = narrow(q);
    let preferred = ab.e - fine;
    let mut e = preferred - shift;
    let tail = !rem.const_is_zero();
    if !tail {
        while e < preferred {
            let (short, r) = div_small(m, 10);
            if r != 0 {
                break;
            }
            m = short;
            e += 1;
        }
    }
    Value {
        neg: false,
        m,
        e,
        tail,
    }
}

/// Compact representations widen their decoded coefficient on entry.
macro_rules! means {
    ($($wide:ident)?) => {
        /// Round the geometric mean √(xy) once. The full product can
        /// exceed the output range. Exact runtime results prefer the
        /// average input scale rounded toward positive infinity.
        ///
        /// # Errors
        ///
        /// A negative nonzero operand gives [`ConversionError::NonFinite`].
        /// For valid pairs either zero gives positive zero at the declared
        /// scale, or scale zero for a runtime format.
        pub const fn checked_geometric_mean(
            self,
            rhs: Self,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            self.checked_pair_mean(rhs, mode, Mean::Geometric)
        }

        /// Round the harmonic mean 2xy/(x+y) once. Exact runtime
        /// quotients prefer the coarser input scale, extending as needed
        /// for a terminating result. Inexact results use the finest
        /// fitting scale.
        ///
        /// # Errors
        ///
        /// A negative nonzero operand gives [`ConversionError::NonFinite`].
        /// For valid pairs either zero gives positive zero at the declared
        /// scale, or scale zero for a runtime format. This includes (0,0).
        pub const fn checked_harmonic_mean(
            self,
            rhs: Self,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            self.checked_pair_mean(rhs, mode, Mean::Harmonic)
        }

        /// Round the arithmetic-geometric mean of two nonnegative values.
        /// Equal positive inputs prefer the finer input scale. Either
        /// zero gives positive zero at the fixed scale or runtime scale zero.
        ///
        /// # Errors
        ///
        /// Negative nonzero inputs give [`ConversionError::NonFinite`].
        /// If 64 steps with normalized 151-digit bounds do not resolve
        /// the rounded result and scale, return [`ConversionError::Inexact`].
        pub const fn checked_arithmetic_geometric_mean(
            self,
            rhs: Self,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            self.checked_pair_mean(rhs, mode, Mean::ArithmeticGeometric)
        }

        /// Compare full projections, including runtime scale. Both
        /// endpoints are positive and the result is between the inputs.
        const fn checked_agm_positive(
            a: Value,
            b: Value,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            let Some(mut bounds) = agm::Bounds::new(a, b) else {
                return Self::fit(if a.e <= b.e { a } else { b }, Some(mode));
            };
            let mut steps = 0;
            while steps < 64 {
                let (lo, hi) = bounds.advance();
                if let (Ok(lower), Ok(upper)) =
                    (Self::fit(lo, Some(mode)), Self::fit(hi, Some(mode)))
                {
                    let l = lower.fields()$(.$wide())?;
                    let h = upper.fields()$(.$wide())?;
                    if l.e == h.e && l.m.const_eq(&h.m) {
                        return Ok(lower);
                    }
                }
                steps += 1;
            }
            Err(ConversionError::Inexact)
        }

        /// Check the shared domain before handling zero.
        const fn checked_pair_mean(
            self,
            rhs: Self,
            mode: Rounding,
            mean: Mean,
        ) -> Result<Self, ConversionError> {
            let a = self.fields()$(.$wide())?;
            let b = rhs.fields()$(.$wide())?;
            if (a.neg && !a.exact_zero()) || (b.neg && !b.exact_zero()) {
                return Err(ConversionError::NonFinite);
            }
            if a.exact_zero() || b.exact_zero() {
                return Ok(Self::ZERO);
            }
            match mean {
                Mean::Geometric => Self::fit(products::product(a, b).sqrt(77), Some(mode)),
                Mean::Harmonic => Self::fit(harmonic(a, b, products::product(a, b)), Some(mode)),
                Mean::ArithmeticGeometric => Self::checked_agm_positive(a, b, mode),
            }
        }
    }
}

impl<const S: i16> Fixed32<S> {
    means!(wide);
}
impl<const S: i16> Fixed64<S> {
    means!(wide);
}
impl<const S: i16> Fixed96<S> {
    means!(wide);
}
impl<const S: i16> Fixed128<S> {
    means!(wide);
}
impl<const S: i16> Fixed256<S> {
    means!();
}
impl<const P: i16, const S: i16> Numeric<P, S>
where
    (): NumericPrecision<P>,
{
    means!();
}
impl Scaled96 {
    means!(wide);
}
impl Scaled128 {
    means!(wide);
}
impl Scaled256 {
    means!();
}
impl Compact64 {
    means!(wide);
}
impl DotNetDecimal {
    means!(wide);
}
