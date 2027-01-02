//! Binary64 expansions with exact, checked arithmetic.

mod quad;
#[cfg(feature = "alloc")]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod variable;
pub use quad::QuadDouble;
#[cfg(feature = "alloc")]
pub use variable::FloatExpansion;

use crate::{ConversionError, binary::finite_parts};

/// A finite binary64 expansion. Its exact value is the mathematical sum of
/// [`hi`](Self::hi) and [`lo`](Self::lo). The high component is the nearest
/// `f64`, breaking ties to even. The low component holds the exact residual.
///
/// [`Self::two_sum`] and [`Self::two_prod`] split one binary64 operation.
/// Further arithmetic on pairs succeeds only if the result still fits in
/// two components. This requires ordinary IEEE binary64 arithmetic with
/// gradual underflow and rounding to nearest with ties to even.
///
/// ```
/// use numkit::DoubleDouble;
///
/// let x = 1.0 + f64::EPSILON;
/// let y = 1.0 - f64::EPSILON;
/// let product = DoubleDouble::two_prod(x, y)?;
/// assert_eq!(product.hi(), 1.0);
/// assert_eq!(product.lo(), -f64::EPSILON * f64::EPSILON);
/// let diff = product.try_sub(DoubleDouble::from_f64(1.0)?)?;
/// assert_eq!(diff.hi(), product.lo());
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[must_use]
pub struct DoubleDouble {
    /// Most significant component.
    hi: f64,
    /// Error of rounding the mathematical sum to `hi`.
    lo: f64,
}

impl DoubleDouble {
    /// An exact singleton, preserving signed zero.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for an infinity or NaN.
    pub const fn from_f64(x: f64) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self { hi: x, lo: 0.0 })
    }

    /// Nearest binary64 value of the expansion.
    pub const fn hi(self) -> f64 {
        self.hi
    }

    /// Exact residual of rounding to [`Self::hi`].
    pub const fn lo(self) -> f64 {
        self.lo
    }

    /// Split `a + b` exactly, or normalize two components in either order.
    /// The high component preserves the zero sign of the binary64 sum.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for an infinity or NaN, and
    /// [`ConversionError::Range`] if the rounded sum overflows.
    pub const fn two_sum(a: f64, b: f64) -> Result<Self, ConversionError> {
        if !a.is_finite() || !b.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let hi = a + b;
        if !hi.is_finite() {
            return Err(ConversionError::Range);
        }
        // FastTwoSum with the larger magnitude first. This ordering also
        // prevents overflow in the reconstruction near f64::MAX.
        let (x, y) = if a.abs() < b.abs() { (b, a) } else { (a, b) };
        let lo = y - (hi - x);
        Ok(Self {
            hi,
            lo: if lo == 0.0 { 0.0 } else { lo },
        })
    }

    /// Split `a * b` exactly. The high component preserves the zero sign of
    /// the binary64 product. No fused hardware operation is required.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for an infinity or NaN,
    /// [`ConversionError::Range`] on rounded product overflow, and
    /// [`ConversionError::Inexact`] when the product is not a multiple of
    /// 2⁻¹⁰⁷⁴. This last case is possible even for a normal high component.
    pub const fn two_prod(a: f64, b: f64) -> Result<Self, ConversionError> {
        if !a.is_finite() || !b.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let hi = a * b;
        if !hi.is_finite() {
            return Err(ConversionError::Range);
        }
        let (x, ex) = finite_parts(a);
        let (y, ey) = finite_parts(b);
        let e = ex + ey;
        // Each exponent is at least -1074. If their sum falls below it,
        // both are negative, so finite_parts has made both factors odd.
        if e < -1074 {
            return Err(ConversionError::Inexact);
        }
        let m = x as i128 * y as i128;
        if m < 1 << 53 {
            return Ok(Self { hi, lo: 0.0 });
        }
        // Align the rounded magnitude with the 106-bit exact product.
        // At least one low bit was discarded, so eh >= e. Even a carry
        // past the leading bit fits in 107 bits. The residual magnitude
        // is at most 2^52 and scales exactly, including into subnormals.
        let (h, eh) = finite_parts(hi);
        let delta = m - ((h as i128) << (eh - e));
        let unit = if e < -1022 {
            f64::from_bits(1 << (e + 1074))
        } else {
            f64::from_bits(((e + 1023) as u64) << 52)
        };
        let signed = if hi.is_sign_negative() { -delta } else { delta };
        Ok(Self {
            hi,
            lo: signed as f64 * unit,
        })
    }

    /// Add two expansions exactly. Exact cancellation returns positive zero;
    /// adding two negative zeros returns negative zero.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Inexact`] if the sum needs more than
    /// two components and [`ConversionError::Range`] on intermediate overflow.
    pub fn try_add(self, rhs: Self) -> Result<Self, ConversionError> {
        if self.hi == 0.0 && rhs.hi == 0.0 {
            return Self::from_f64(self.hi + rhs.hi);
        }
        // Cancel large opposite components before adding the tails.
        // Combining tails with one high component first can overflow
        // even when the two high components cancel exactly.
        let high = Self::two_sum(self.hi, rhs.hi)?;
        Self::collect([self.lo, rhs.lo, high.lo, high.hi])
    }

    /// Subtract two expansions exactly. Exact cancellation returns positive zero;
    /// subtracting positive zero from negative zero returns negative zero.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Inexact`] if the difference needs more than
    /// two components and [`ConversionError::Range`] on intermediate overflow.
    pub fn try_sub(self, rhs: Self) -> Result<Self, ConversionError> {
        self.try_add(Self {
            hi: -rhs.hi,
            lo: -rhs.lo,
        })
    }

    /// Multiply two expansions exactly. A zero product preserves its sign.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Inexact`] if a component product has bits
    /// below 2⁻¹⁰⁷⁴ or if the result needs more than two components.
    /// Intermediate overflow returns [`ConversionError::Range`].
    pub fn try_mul(self, rhs: Self) -> Result<Self, ConversionError> {
        let hh = Self::two_prod(self.hi, rhs.hi)?;
        if self.lo == 0.0 && rhs.lo == 0.0 || self.hi == 0.0 || rhs.hi == 0.0 {
            return Ok(hh);
        }
        let hl = Self::two_prod(self.hi, rhs.lo)?;
        let lh = Self::two_prod(self.lo, rhs.hi)?;
        let ll = Self::two_prod(self.lo, rhs.lo)?;
        Self::collect([ll.lo, ll.hi, lh.lo, lh.hi, hl.lo, hl.hi, hh.lo, hh.hi])
    }

    /// Collect the leading two components and check the remainder.
    fn collect<const N: usize>(mut terms: [f64; N]) -> Result<Self, ConversionError> {
        let [hi, lo] = Self::normalize(&mut terms)?;
        Ok(Self { hi, lo })
    }

    /// Grow a nonoverlapping expansion in place (Shewchuk's grow-expansion).
    /// Each new term sweeps the smaller partials first. Zeros can remain
    /// anywhere, but the nonzero partials are in increasing magnitude order.
    fn normalize<const K: usize>(terms: &mut [f64]) -> Result<[f64; K], ConversionError> {
        for i in 1..terms.len() {
            let (partials, rest) = terms.split_at_mut(i);
            if let Some(x) = rest.first_mut() {
                for y in partials {
                    let sum = Self::two_sum(*x, *y)?;
                    *x = sum.hi;
                    *y = sum.lo;
                }
            }
        }
        let mut result = [0.0; K];
        for component in &mut result {
            *component = Self::take_high(terms)?;
        }
        if terms.iter().any(|&x| x != 0.0) {
            return Err(ConversionError::Inexact);
        }
        Ok(result)
    }

    /// Remove the nearest binary64 component, retaining the exact remainder.
    fn take_high(terms: &mut [f64]) -> Result<f64, ConversionError> {
        let mut high = 0.0;
        let mut rest = terms.iter_mut().rev();
        while let Some(term) = rest.next() {
            let Self { hi, lo } = Self::two_sum(high, *term)?;
            high = hi;
            *term = lo;
            if lo != 0.0 {
                // Lower partials together are smaller than the least bit
                // of this term. They can change the rounded high part only
                // at a midpoint. The first nonzero one gives their sign.
                if let Some(next) = rest.find(|x| **x != 0.0)
                    && next.is_sign_negative() == lo.is_sign_negative()
                {
                    let step = lo + lo;
                    let other = hi + step;
                    if other - hi == step {
                        high = other;
                        *term = -lo;
                    }
                }
                break;
            }
        }
        Ok(high)
    }
}
