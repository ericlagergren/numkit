//! IEEE binary128 interchange for arbitrary-precision decimal and rational values.
//! All significands and midpoint comparisons use integer arithmetic.

use core::cmp::Ordering;

#[cfg(feature = "apr")]
use num_bigint::Sign;
use num_integer::Integer;

#[cfg(feature = "apd")]
use crate::Decimal;
#[cfg(feature = "apr")]
use crate::{BigInt, ConversionError, Rational};
use crate::{BigUint, Conversion, Rounding};

/// Most significant bit of a binary128 encoding.
const SIGN: u128 = 1 << 127;
/// A normal significand has 112 explicit bits and one hidden bit.
const HIDDEN: u128 = 1 << 112;
/// All exponent bits set and a zero fraction.
const INF: u128 = 0x7fff << 112;
/// Half the least positive subnormal is 2^-16495.
const MID: i64 = -16495;

/// Decode a finite magnitude as an integer times a power of two.
/// Removing factors of two from a fractional input shortens its exact
/// decimal expansion, e.g. the value one requires no fractional places.
const fn parts(bits: u128) -> (u128, i32) {
    let field = ((bits & !SIGN) >> 112) as i32;
    let mut m = bits & (HIDDEN - 1);
    let mut e = if field == 0 {
        -16494
    } else {
        m |= HIDDEN;
        field - 16383 - 112
    };
    if m == 0 {
        return (0, 0);
    }
    if e < 0 {
        let zeros = m.trailing_zeros() as i32;
        let shift = if zeros < -e { zeros } else { -e };
        m >>= shift;
        e += shift;
    }
    (m, e)
}

/// Apply the same signed rounding policy as the narrower formats.
/// Incrementing the magnitude carries across subnormal and overflow boundaries.
const fn round(bits: u128, neg: bool, half: Ordering, mode: Rounding) -> (u128, Ordering) {
    let up = mode.increment(neg, (bits & 1) as u8, half);
    let order = if up != neg {
        Ordering::Greater
    } else {
        Ordering::Less
    };
    (((neg as u128) << 127) | (bits + up as u128), order)
}

/// Round n/d directly on the binary128 grid. A sticky tail can only be
/// supplied by the decimal path, which truncates on a grid finer than
/// every binary128 value and midpoint.
fn ratio(
    mut n: BigUint,
    mut d: BigUint,
    neg: bool,
    sticky: bool,
    mode: Rounding,
) -> (u128, Ordering) {
    let sign = (neg as u128) << 127;
    if n == BigUint::ZERO {
        return if sticky {
            round(0, neg, Ordering::Less, mode)
        } else {
            (sign, Ordering::Equal)
        };
    }
    let gap = n.bits() as i64 - d.bits() as i64;
    if gap > 16384 {
        return round(INF - 1, neg, Ordering::Greater, mode);
    }
    if gap < MID {
        return round(0, neg, Ordering::Less, mode);
    }
    // The leading exponent is gap or gap-1. Compare before aligning the
    // final quotient so that no subnormal is rounded twice.
    let below = if gap < 0 {
        (&n << (-gap) as usize) < d
    } else {
        n < (&d << gap as usize)
    };
    let e = gap - i64::from(below);
    if e > 16383 {
        return round(INF - 1, neg, Ordering::Greater, mode);
    }
    if e < MID {
        return round(0, neg, Ordering::Less, mode);
    }
    let binade = e.max(-16382);
    let unit = binade - 112;
    if unit < 0 {
        n <<= (-unit) as usize;
    } else {
        d <<= unit as usize;
    }
    let (q, r) = n.div_rem(&d);
    // q is strictly below 2^113. Its leading bit adds one to the
    // exponent field for every normal number, including the smallest.
    let mut limbs = q.iter_u64_digits();
    let lo = u128::from(limbs.next().unwrap_or(0));
    let hi = u128::from(limbs.next().unwrap_or(0));
    let bits = (((binade + 16382) as u128) << 112) + ((hi << 64) | lo);
    if r == BigUint::ZERO && !sticky {
        return (sign | bits, Ordering::Equal);
    }
    let mut half = (r << 1usize).cmp(&d);
    if sticky && half == Ordering::Equal {
        half = Ordering::Greater;
    }
    round(bits, neg, half, mode)
}

/// Wrap an ordered result. A NaN has no ordering and loses its payload.
const fn converted(bits: u128, order: Option<Ordering>) -> Conversion<u128> {
    if matches!(order, Some(Ordering::Equal)) {
        Conversion::Exact(bits)
    } else {
        Conversion::Inexact(bits)
    }
}

#[cfg(feature = "apd")]
impl Decimal {
    /// Decode raw IEEE binary128 bits without an intermediate binary64.
    /// Every finite value is exact. Preserve signed zeros and infinities.
    /// NaNs become signed quiet NaNs without payload and return `Inexact`.
    ///
    /// ```
    /// use numkit::Decimal;
    /// let bits = 0x3fff_0000_0000_0000_0000_0000_0000_0001;
    /// let x = Decimal::from_binary128_bits(bits).into_value();
    /// assert!(x > Decimal::ONE);
    /// assert_eq!(x.to_binary128_bits().value(), bits);
    /// ```
    pub fn from_binary128_bits(bits: u128) -> Conversion<Self> {
        let neg = bits & SIGN != 0;
        match (bits & !SIGN).cmp(&INF) {
            Ordering::Greater => return Conversion::Inexact(Self::NAN.with_sign(neg)),
            Ordering::Equal => return Conversion::Exact(Self::INFINITY.with_sign(neg)),
            Ordering::Less => {}
        }
        let (m, e) = parts(bits);
        let n = BigUint::from(m);
        let coefficient = if e < 0 {
            n * BigUint::from(5u8).pow(e.unsigned_abs())
        } else {
            n << e as usize
        };
        Conversion::Exact(Self::raw(neg, coefficient.into(), i64::from(e.min(0))))
    }

    /// Round to IEEE binary128 bits with ties to even. NaNs lose their
    /// payload and signaling state, preserving the sign.
    pub fn to_binary128_bits(&self) -> Conversion<u128> {
        let (bits, order) = self.to_binary128_bits_round(Rounding::HalfEven);
        converted(bits, order)
    }

    /// Round once to binary128. The ordering compares the signed result
    /// with the input. NaNs produce a signed quiet NaN and `None`.
    /// Underflow preserves the sign. As in [`Self::to_f64_round`],
    /// [`Rounding::ZeroFiveUp`] rounds an inexact result to odd.
    pub fn to_binary128_bits_round(&self, mode: Rounding) -> (u128, Option<Ordering>) {
        let sign = (self.neg as u128) << 127;
        if self.is_nan() {
            return (sign | INF | (HIDDEN >> 1), None);
        }
        if !self.is_finite() {
            return (sign | INF, Some(Ordering::Equal));
        }
        if self.is_zero() {
            return (sign, Some(Ordering::Equal));
        }
        let (bits, order) = match self.adjusted() {
            ..=-4967 => round(0, self.neg, Ordering::Less, mode),
            4933.. => round(INF - 1, self.neg, Ordering::Greater, mode),
            _ => {
                // Every binary128 value and midpoint is an integer times
                // 10^-16495. A tail past this grid can only break a tie
                // or make an otherwise exact value inexact.
                let (mut n, exp, sticky) = if self.exp < MID {
                    let (top, lost, _) = self.coeff.discard(MID - self.exp, false);
                    (top.big(), MID, lost)
                } else {
                    (self.coeff.big(), self.exp, false)
                };
                let mut d = BigUint::from(1u8);
                let power = BigUint::from(10u8).pow(exp.unsigned_abs() as u32);
                if exp < 0 {
                    d = power;
                } else {
                    n *= power;
                }
                ratio(n, d, self.neg, sticky, mode)
            }
        };
        (bits, Some(order))
    }
}

#[cfg(feature = "apr")]
impl Rational {
    /// Represent raw IEEE binary128 bits as an exact reduced fraction.
    /// Both signs of zero give rational zero.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for infinities and NaNs.
    pub fn from_binary128_bits(bits: u128) -> Result<Self, ConversionError> {
        if bits & !SIGN >= INF {
            return Err(ConversionError::NonFinite);
        }
        let (m, e) = parts(bits);
        let n = BigInt::from(m) << e.max(0) as usize;
        let d = BigUint::from(1u8) << (-e).max(0) as usize;
        Self::from_ratio(if bits & SIGN == 0 { n } else { -n }, d)
    }

    /// Round directly to raw IEEE binary128 bits with ties to even.
    pub fn to_binary128_bits(&self) -> Conversion<u128> {
        let (bits, order) = self.to_binary128_bits_round(Rounding::HalfEven);
        converted(bits, Some(order))
    }

    /// Round once to raw binary128 bits. The ordering compares the signed
    /// result with the exact fraction. Exact zero gives positive zero.
    /// For overflow, underflow and rounding to odd see [`Self::to_f64_round`].
    pub fn to_binary128_bits_round(&self, mode: Rounding) -> (u128, Ordering) {
        let (sign, n) = self.numerator().into_parts();
        ratio(n, self.denominator(), sign == Sign::Minus, false, mode)
    }
}
