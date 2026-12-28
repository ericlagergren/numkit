//! Allocation-free roots and powers with a reduced rational exponent.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256,
};
use crate::{
    ConversionError, Rounding,
    bounded::{Value, Wide, digits, power},
    cancel,
    elementary::{integer_power, rational_root},
    interchange::fixed_power_bounds,
};

/// Restore a positive power's preferred scale without appending
/// more zeros than one extra rounding digit could require.
const fn preferred(mut v: Value, exponent: i64) -> Value {
    let room = 78 - digits(v.m);
    if v.e > exponent && room > 0 {
        let gap = v.e - exponent;
        let pad = if gap < room { gap } else { room };
        v.m = v.m.wrapping_mul(power(pad as usize));
        v.e -= pad;
    }
    v
}

/// Power of a terminating root. Exponent-only products can far exceed
/// the integer kernel's cutoff, even for an input with one digit.
const fn exact(mut v: Value, m: u32, reciprocal: bool, exponent: i64) -> Option<Value> {
    if m == 1 {
        return Some(if reciprocal {
            Value::guarded_quotient(Value::new(false, Wide::ONE, 0), v, 77)
        } else {
            v
        });
    }
    v.strip(77);
    if v.m.const_eq(&Wide::ONE) {
        // |v.e| <= 2^31+76 and m <= 2^31. Outside ±2^40 every
        // destination must overflow or round below half a quantum.
        let e = if reciprocal { -v.e } else { v.e } * m as i64;
        if e.unsigned_abs() > (1 << 40) {
            v.e = if e < 0 { -(1 << 40) } else { 1 << 40 };
            return Some(v);
        }
        v.e = e;
    } else if let Some(result) = integer_power(&v.elementary(), m, reciprocal, v.neg) {
        v = result;
    } else {
        return None;
    }
    Some(if reciprocal {
        v
    } else {
        preferred(v, exponent)
    })
}

/// Return one sufficient rounding input, or two endpoints to compare.
const fn rational_power(
    mut x: Value,
    numerator: i32,
    denominator: u32,
) -> Result<(Value, Option<Value>), ConversionError> {
    let zero = x.exact_zero();
    if denominator == 0 || (zero && numerator == 0) {
        return Err(ConversionError::NonFinite);
    }
    if numerator == 0 {
        return Ok((Value::new(false, Wide::ONE, 0), None));
    }
    let a = numerator.unsigned_abs();
    let g = if a == 1 {
        1
    } else {
        cancel::word(a as u64, denominator as u64) as u32
    };
    let (m, n) = (a / g, denominator / g);
    if x.neg && !zero && n.is_multiple_of(2) {
        return Err(ConversionError::NonFinite);
    }
    let reciprocal = numerator < 0;
    x.neg = x.neg && !m.is_multiple_of(2);
    let exponent = (x.e * m as i64).div_euclid(n as i64);
    if zero {
        if reciprocal {
            return Err(ConversionError::DivisionByZero);
        }
        return Ok((Value::new(x.neg, Wide::ZERO, exponent), None));
    }
    if let Some(v) = rational_root(&x.elementary(), n)
        && let Some(y) = exact(v, m, reciprocal, exponent)
    {
        return Ok((y, None));
    }
    let (a, b) = fixed_power_bounds(x, m, n, reciprocal);
    Ok((a, Some(b)))
}

/// Endpoints have the same sign. Include the quantum in their agreement.
const fn agree(a: Value, b: Value) -> bool {
    a.neg == b.neg && a.e == b.e && a.m.const_eq(&b.m)
}

/// The same rounding test for compact and wide coefficient storage.
macro_rules! roots {
    ($($wide:ident)?) => {
        /// Round the real nth root at this format's scale. A runtime
        /// format prefers the input scale divided by n and rounded up,
        /// extending to the finest fitting scale for an inexact result.
        /// Zero retains its sign and uses that preferred or fixed scale.
        ///
        /// # Errors
        ///
        /// A zero degree or an even root of a negative nonzero value gives
        /// [`ConversionError::NonFinite`]. Overflow gives [`ConversionError::Range`].
        /// [`ConversionError::Inexact`] means the fixed workspace could not
        /// resolve rounding of an irrational result.
        pub const fn checked_nth_root(
            self,
            n: u32,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            self.checked_pow_ratio(1, n, mode)
        }

        /// Round the reciprocal of the real nth root directly, without
        /// rounding the root first. Exact runtime division prefers the
        /// negative of the root's preferred scale.
        ///
        /// # Errors
        ///
        /// The domain, range and rounding errors of [`Self::checked_nth_root`]
        /// also apply. Zero with a positive degree gives
        /// [`ConversionError::DivisionByZero`].
        pub const fn checked_recip_nth_root(
            self,
            n: u32,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            self.checked_pow_ratio(-1, n, mode)
        }

        /// Raise this value to a signed rational power, rounding once
        /// at the destination. Reduce the exponent before deciding the
        /// sign or domain. A negative nonzero base needs an odd reduced
        /// denominator. Runtime results prefer the input scale times the
        /// reduced exponent magnitude rounded up, negated for reciprocals.
        ///
        /// # Errors
        ///
        /// A zero denominator, zero to the zeroth power or a nonreal
        /// result gives [`ConversionError::NonFinite`]. Zero to a negative
        /// power gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the bounded
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_pow_ratio(
            self,
            numerator: i32,
            denominator: u32,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            if numerator == 1 {
                match denominator {
                    1 => return Ok(self),
                    2 => return self.try_sqrt_round(mode),
                    _ => {}
                }
            }
            let x = self.fields()$(.$wide())?;
            let (a, b) = match rational_power(x, numerator, denominator) {
                Ok(bounds) => bounds,
                Err(e) => return Err(e),
            };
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
    roots!(wide);
}
impl<const S: i16> Fixed64<S> {
    roots!(wide);
}
impl<const S: i16> Fixed96<S> {
    roots!(wide);
}
impl<const S: i16> Fixed128<S> {
    roots!(wide);
}
impl<const S: i16> Fixed256<S> {
    roots!();
}
impl<const P: i16, const S: i16> Numeric<P, S>
where
    (): NumericPrecision<P>,
{
    roots!();
}
impl Scaled96 {
    roots!(wide);
}
impl Scaled128 {
    roots!(wide);
}
impl Scaled256 {
    roots!();
}
impl Compact64 {
    roots!(wide);
}
impl DotNetDecimal {
    roots!(wide);
}
