//! Allocation-free roots and their reciprocals. Resolve every rational
//! root before calling the bounded power kernel for irrational ones.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256,
};
use crate::{
    ConversionError, Rounding,
    bounded::{Value, Wide},
    elementary::rational_root,
    interchange::fixed_root_bounds,
};

/// Return one sufficient rounding input, or two endpoints to compare.
const fn root(
    x: Value,
    n: u32,
    reciprocal: bool,
) -> Result<(Value, Option<Value>), ConversionError> {
    if n == 0 || (x.neg && !x.exact_zero() && n.is_multiple_of(2)) {
        return Err(ConversionError::NonFinite);
    }
    if x.exact_zero() {
        if reciprocal {
            return Err(ConversionError::DivisionByZero);
        }
        let z = Value::new(x.neg, Wide::ZERO, x.e.div_euclid(n as i64));
        return Ok((z, None));
    }
    if let Some(v) = rational_root(&x.elementary(), n) {
        let y = if reciprocal {
            // The exact root fits in 256 bits. Keep a guard digit for
            // even the widest destination and carry the division tail.
            Value::guarded_quotient(Value::new(false, Wide::ONE, 0), v, 77)
        } else {
            v
        };
        return Ok((y, None));
    }
    let (a, b) = fixed_root_bounds(x, n, reciprocal);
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
            match n {
                1 => Ok(self),
                2 => self.try_sqrt_round(mode),
                _ => self.checked_root(n, false, mode),
            }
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
            self.checked_root(n, true, mode)
        }

        /// Fit both endpoints independently. A lone overflow is ambiguous.
        const fn checked_root(
            self,
            n: u32,
            reciprocal: bool,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            let x = self.fields()$(.$wide())?;
            let (a, b) = match root(x, n, reciprocal) {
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
