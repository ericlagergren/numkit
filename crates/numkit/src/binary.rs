//! Binary floating-point values and conversions. Enable `alloc` for arbitrary precision.

#[cfg(feature = "apb")]
mod float;
#[cfg(feature = "apb")]
pub use float::{Context, Float};

mod half;
#[cfg(feature = "poly")]
mod search;
use core::cmp::Ordering;

pub use half::HalfFormat;
pub(crate) use half::signed16;

use self::Conversion::{Exact, Inexact};
use crate::{
    Rounding,
    bounded::{Value, Wide, compact::POW10},
    limbs,
};

/// A converted value together with whether it represents the input exactly.
///
/// Both variants contain a usable result. Match on the variant to handle
/// rounding explicitly, or call [`Self::into_value`] to accept either result.
///
/// ```
/// use numkit::{Conversion, Fixed64};
/// assert_eq!(Fixed64::<2>::from_raw(125).to_f64(), Conversion::Exact(1.25));
/// assert_eq!(Fixed64::<2>::from_raw(10).to_f64(), Conversion::Inexact(0.1));
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[must_use]
pub enum Conversion<T> {
    /// The destination represents the input exactly.
    Exact(T),
    /// Rounding or loss of information was necessary.
    Inexact(T),
}

impl<T> Conversion<T> {
    /// Take the converted value regardless of exactness, including for
    /// types that own heap storage.
    pub fn into_value(self) -> T {
        match self {
            Exact(x) | Inexact(x) => x,
        }
    }

    /// Whether the conversion preserved the value exactly.
    pub const fn is_exact(&self) -> bool {
        matches!(self, Exact(_))
    }
}

impl<T: Copy> Conversion<T> {
    /// Like [`Self::into_value`], usable in constant expressions for copyable types.
    pub const fn value(self) -> T {
        match self {
            Exact(x) | Inexact(x) => x,
        }
    }
}

/// Widen binary32 exactly. A floating-point cast alone need not preserve
/// the sign of a NaN.
pub(crate) const fn widen(x: f32) -> f64 {
    if x.is_nan() {
        f64::from_bits(f64::NAN.to_bits() | ((x.is_sign_negative() as u64) << 63))
    } else {
        x as f64
    }
}

/// Rust formats f32 and f64 with the shortest round-tripping decimal
/// significand when no precision is given. Scientific notation bounds
/// the output to 17 significant digits and a three-digit exponent.
/// Keep the original binary width when selecting the decimal.
pub(crate) fn shortest(
    x: impl core::fmt::LowerExp,
) -> Result<(bool, u128, i64), crate::ConversionError> {
    use core::fmt::Write;

    let mut buf = crate::literal::Buffer::default();
    write!(buf, "{x:e}").map_err(|_| crate::ConversionError::Range)?;
    let s = buf.text().map_err(|_| crate::ConversionError::Invalid)?;
    // Only NaN and infinity lack a finite significand here.
    crate::literal::short_runtime(s).ok_or(crate::ConversionError::NonFinite)
}

/// Decompose a finite magnitude as m × 2^e. Cancel factors of two
/// only up to exponent zero, so integers retain their preferred scale.
pub(crate) const fn finite_parts(x: f64) -> (u64, i32) {
    debug_assert!(x.is_finite());
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 2047) as i32;
    let fraction = bits & ((1 << 52) - 1);
    if biased == 0 && fraction == 0 {
        return (0, 0);
    }
    let m = fraction | if biased == 0 { 0 } else { 1 << 52 };
    let e = if biased == 0 { -1074 } else { biased - 1075 };
    reduced_parts(m, e)
}

/// Cancel common powers of two from a nonzero dyadic magnitude.
const fn reduced_parts(m: u64, e: i32) -> (u64, i32) {
    if e >= 0 {
        return (m, e);
    }
    let zeros = m.trailing_zeros() as i32;
    let shift = if zeros < -e { zeros } else { -e };
    (m >> shift, e + shift)
}

/// Multiply by powers of five in single-word chunks. Callers bound the
/// exponent so that the product fits in N limbs.
pub(crate) const fn scale_fives<const N: usize>(mut n: [u64; N], mut k: u32) -> [u64; N] {
    while k >= 27 {
        n = limbs::scale(n, 5u64.pow(27), 0).0;
        k -= 27;
    }
    if k == 0 {
        n
    } else {
        limbs::scale(n, 5u64.pow(k), 0).0
    }
}

/// Convert a finite binary64 input for any bounded decimal. Keep the
/// exact coefficient when it fits, otherwise retain at least 80 leading
/// digits and a sticky bit. The widest destination keeps 77 digits.
pub(crate) const fn finite(x: f64) -> Value {
    let neg = x.is_sign_negative();
    let (m, e) = finite_parts(x);
    if e >= 0 {
        if e <= 512 - 53 {
            return Value::new(
                neg,
                Wide::from_limbs(limbs::shift_left(limbs::word(m), e as u32)),
                0,
            );
        }
        // Even the largest finite binary64 integer fits in 1024 bits.
        let n = limbs::shift_left::<16>(limbs::word(m), e as u32);
        return quotient(neg, &n, &[1], 0);
    }

    // 2^-k = 5^k × 10^-k. Seven chunks of 5^27 and the 53-bit
    // significand fit in 512 bits. For larger k, absorb two chunks
    // to keep the remaining power of two below 2^1024 even at k=1074.
    let k = (-e) as u32;
    if k <= 7 * 27 {
        let n = scale_fives(limbs::word(m), k);
        return Value::new(neg, Wide::from_limbs(n), e as i64);
    }
    let n = scale_fives::<4>(limbs::word(m), 54);
    let d = limbs::shift_left::<16>(limbs::word(1), k - 54);
    quotient(neg, &n, &d, -54)
}

/// Align a large binary ratio at a decimal quantum without rounding it.
const fn quotient(neg: bool, n: &[u64], d: &[u64], exp: i64) -> Value {
    let (m, places, tail) = limbs::quotient(n, d);
    Value {
        neg,
        m: Wide::from_limbs(m),
        e: exp - places,
        tail,
    }
}

/// For k through 22, 5^k fits in 53 bits, so 10^k is exact in
/// binary64. Keep the odd factor alongside it for the exactness test.
#[expect(
    clippy::indexing_slicing,
    reason = "the loop builds the table at compile time"
)]
const EXACT_POWERS: [(u64, f64); 23] = {
    let mut table = [(1, 1.0); 23];
    let mut k = 1;
    while k < table.len() {
        table[k] = (5u64.pow(k as u32), POW10[k] as f64);
        k += 1;
    }
    table
};

/// One operation on exactly representable operands rounds just once.
#[inline]
#[expect(
    clippy::indexing_slicing,
    reason = "direct checks the exponent against EXACT_POWERS"
)]
const fn inline_f64(n: u128, exp: i32) -> Conversion<u64> {
    let (value, exact) = if exp == 0 {
        if n <= 1 << 53 {
            return Exact((n as i64 as f64).to_bits());
        }
        (n as f64, n >> n.trailing_zeros() < 1 << 53)
    } else {
        let (five, ten) = EXACT_POWERS[exp.unsigned_abs() as usize];
        // The caller bounded the coefficient by 2^53.
        let m = n as i64 as f64;
        if exp < 0 {
            (m / ten, (n as u64).is_multiple_of(five))
        } else {
            let odd = n >> n.trailing_zeros();
            (m * ten, odd * (five as u128) < 1 << 53)
        }
    };
    if exact {
        Exact(value.to_bits())
    } else {
        Inexact(value.to_bits())
    }
}

/// Destination layout. Results are unsigned bit patterns until the sign is applied.
#[derive(Clone, Copy)]
pub(crate) struct Format {
    /// Number of explicitly stored significand bits.
    fraction: i32,
    /// Exponent bias, also the largest normal exponent.
    bias: i32,
    /// Adjusted decimal exponent of half the least subnormal.
    min_decimal: i64,
    /// Adjusted decimal exponent of the largest finite value.
    max_decimal: i64,
}

/// IEEE binary64.
pub(crate) const F64: Format = Format {
    fraction: 52,
    bias: 1023,
    min_decimal: -324,
    max_decimal: 308,
};

/// IEEE binary32 rounds directly, avoiding a second rounding through binary64.
pub(crate) const F32: Format = Format {
    fraction: 23,
    bias: 127,
    min_decimal: -46,
    max_decimal: 38,
};

/// Apply the sign even to zero and NaN.
pub(crate) const fn signed64(neg: bool, bits: Conversion<u64>) -> Conversion<f64> {
    let x = f64::from_bits(bits.value() | ((neg as u64) << 63));
    if bits.is_exact() {
        Exact(x)
    } else {
        Inexact(x)
    }
}

/// Apply the sign to a binary32 result.
pub(crate) const fn signed32(neg: bool, bits: Conversion<u64>) -> Conversion<f32> {
    let x = f32::from_bits(bits.value() as u32 | ((neg as u32) << 31));
    if bits.is_exact() {
        Exact(x)
    } else {
        Inexact(x)
    }
}

/// The lower magnitude and the position within the gap to its successor.
/// The successor of the largest finite magnitude is encoded as infinity.
pub(crate) struct BinaryCut {
    /// Unsigned destination bits after truncation toward zero.
    bits: u64,
    /// Compare the discarded fraction with half a unit. None means exact.
    half: Option<Ordering>,
}

impl BinaryCut {
    /// Apply the sign to the rounding decision and compare the signed
    /// result with the input. Leave the sign bit to the layout-specific conversion.
    #[inline]
    pub(crate) const fn round(self, neg: bool, mode: Rounding) -> (Conversion<u64>, Ordering) {
        let Some(half) = self.half else {
            return (Exact(self.bits), Ordering::Equal);
        };
        // Binary digits are 0 or 1, so ZeroFiveUp rounds to odd.
        let up = mode.increment(neg, (self.bits & 1) as u8, half);
        let order = if up != neg {
            Ordering::Greater
        } else {
            Ordering::Less
        };
        (Inexact(self.bits + up as u64), order)
    }

    /// Nearest-even rounding depends only on the magnitude.
    #[inline]
    const fn nearest(self) -> Conversion<u64> {
        self.round(false, Rounding::HalfEven).0
    }
}

impl Format {
    /// Infinity has all exponent bits set.
    const fn infinity(self) -> u64 {
        ((2 * self.bias + 1) as u64) << self.fraction
    }

    /// Infinities are exact. Quiet both kinds of NaN and discard the payload.
    pub(crate) const fn special(self, nan: bool) -> Conversion<u64> {
        if nan {
            Inexact(self.infinity() | (1 << (self.fraction - 1)))
        } else {
            Exact(self.infinity())
        }
    }

    /// For gap = bits(n) - bits(d), the leading exponent of n/d is gap
    /// or gap-1. Request one guard bit even in the latter case.
    const fn shift(self, gap: i32) -> i32 {
        self.fraction + 2 - gap
    }

    /// A positive magnitude strictly below half the least subnormal.
    const TINY: BinaryCut = BinaryCut {
        bits: 0,
        half: Some(Ordering::Less),
    };

    /// A magnitude strictly beyond the rounding midpoint above MAX.
    const fn overflow(self) -> BinaryCut {
        BinaryCut {
            bits: self.infinity() - 1,
            half: Some(Ordering::Greater),
        }
    }

    /// q has one or two extra bits, with any further nonzero bits in sticky.
    /// e is the leading exponent assuming two extra bits.
    const fn cut(self, q: u64, mut e: i32, sticky: bool) -> BinaryCut {
        let mut drop = 2;
        if q < 1 << (self.fraction + 2) {
            e -= 1;
            drop = 1;
        }
        if e > self.bias {
            return self.overflow();
        }
        let min = 1 - self.bias;
        if e < min - self.fraction - 1 {
            return Self::TINY;
        }
        if e < min {
            drop += min - e;
            e = min;
        }
        let kept = q >> drop;
        let half = 1 << (drop - 1);
        let lost = q & (2 * half - 1);
        let position = if lost == 0 && !sticky {
            None
        } else if lost < half {
            Some(Ordering::Less)
        } else if lost > half || sticky {
            Some(Ordering::Greater)
        } else {
            Some(Ordering::Equal)
        };
        // Add the implicit bit into the exponent. A rounding carry can
        // produce the smallest normal, the next binade, or infinity.
        let base = ((e - min) as u64) << self.fraction;
        BinaryCut {
            bits: base + kept,
            half: position,
        }
    }

    /// Retain the fast hardware path when only nearest-even is needed.
    #[inline]
    const fn nearest_decimal(self, words: [u64; 4], exp: i64) -> Conversion<u64> {
        let [a, b, c, d] = words;
        if self.fraction == F64.fraction && c | d == 0 {
            let n = (b as u128) << 64 | a as u128;
            if n == 0 {
                return Exact(0);
            }
            if exp == 0 || (n <= 1 << 53 && exp.unsigned_abs() < EXACT_POWERS.len() as u64) {
                return inline_f64(n, exp as i32);
            }
        }
        self.words_cut(words, exp).nearest()
    }

    /// Convert a nonnegative coefficient of at most 256 bits.
    pub(crate) const fn bounded(self, m: Wide, exp: i64) -> Conversion<u64> {
        let [a, b, c, d, ..] = m.into_limbs();
        self.nearest_decimal([a, b, c, d], exp)
    }

    /// Preserve the fraction discarded during decimal-to-binary conversion.
    pub(crate) const fn bounded_cut(self, m: Wide, exp: i64) -> BinaryCut {
        let [a, b, c, d, ..] = m.into_limbs();
        self.words_cut([a, b, c, d], exp)
    }

    /// Use native division when the scaled operands fit, falling back to wide limbs.
    #[expect(clippy::indexing_slicing, reason = "POW10 holds powers through 38")]
    const fn words_cut(self, words: [u64; 4], exp: i64) -> BinaryCut {
        let [a, b, c, d] = words;
        if c | d == 0 {
            let n = (b as u128) << 64 | a as u128;
            if n == 0 {
                return BinaryCut {
                    bits: 0,
                    half: None,
                };
            }
            // 5^31 occupies 72 bits. Aligning the numerator for binary64
            // adds at most 54 bits, so the division still fits in u128.
            // 5^32 needs 75 bits and can exceed that bound.
            let k = exp.unsigned_abs();
            if k <= 31 {
                let power = POW10[k as usize] >> k;
                if exp <= 0 {
                    return self.small(n, power, exp as i32);
                }
                if let Some(product) = n.checked_mul(power) {
                    return self.small(product, 1, exp as i32);
                }
            }
        }
        self.wide(words, exp)
    }

    /// Scale a nonzero coefficient when the native division cannot fit.
    const fn wide(self, [a, b, c, d]: [u64; 4], exp: i64) -> BinaryCut {
        if exp > self.max_decimal {
            return self.overflow();
        }
        // Even 2^256 × 10^-401 (binary64) or 2^256 × 10^-123
        // (binary32) is below half the least subnormal.
        if exp <= self.min_decimal - 77 {
            return Self::TINY;
        }
        let e = exp as i32;
        // The numerator is below 2^256 * 5^308. The denominator
        // needs at most 5^400 with 54 extra bits for division.
        // Both bounds fit in 1024 bits.
        let mut n = [a, b, c, d, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
        let mut den = limbs::word(1);
        let factor = if e >= 0 { &mut n } else { &mut den };
        *factor = scale_fives(*factor, e.unsigned_abs());
        self.ratio(n, den, e)
    }

    /// Callers leave room for the denominator plus 54 bits. Shifting
    /// the denominator instead always leaves it shorter than n.
    const fn small(self, mut n: u128, mut d: u128, exp: i32) -> BinaryCut {
        let gap = d.leading_zeros() as i32 - n.leading_zeros() as i32;
        let shift = self.shift(gap);
        if shift >= 0 {
            n <<= shift;
        } else {
            d <<= -shift;
        }
        self.cut((n / d) as u64, gap + exp, !n.is_multiple_of(d))
    }

    /// Both operands and the denominator with 54 extra bits must fit N limbs.
    const fn ratio<const N: usize>(self, mut n: [u64; N], mut d: [u64; N], exp: i32) -> BinaryCut {
        let gap = limbs::bits(&n) as i32 - limbs::bits(&d) as i32;
        let shift = self.shift(gap);
        if shift >= 0 {
            n = limbs::shift_left(n, shift as u32);
        } else {
            d = limbs::shift_left(d, (-shift) as u32);
        }
        let z = limbs::divide((n, [0; N]), d);
        let q = limbs::pair(z.quotient) as u64;
        self.cut(q, gap + exp, !limbs::is_zero(&z.rem))
    }

    /// A ratio of two unsigned 256-bit components, with a positive denominator.
    pub(crate) const fn rational(self, n: Wide, d: Wide) -> Conversion<u64> {
        self.rational_cut(n, d).nearest()
    }

    /// Preserve the discarded fraction for caller-selected rounding.
    pub(crate) const fn rational_cut(self, n: Wide, d: Wide) -> BinaryCut {
        if n.bit_len() == 0 {
            return BinaryCut {
                bits: 0,
                half: None,
            };
        }
        if n.bit_len() <= 128 && d.bit_len() <= 64 {
            return self.small(limbs::pair(n.into_limbs()), limbs::pair(d.into_limbs()), 0);
        }
        self.ratio(n.into_limbs(), d.into_limbs(), 0)
    }
}

#[cfg(any(feature = "apd", feature = "apr"))]
impl Format {
    /// Half the least subnormal is 2^-150 for binary32 and 2^-1075 for
    /// binary64. Every representable value and midpoint is a multiple of it.
    pub(crate) const fn midpoint_exponent(self) -> i32 {
        -self.bias - self.fraction
    }

    /// Keep the inline path out of the arbitrary-precision division frame.
    #[cfg(feature = "apd")]
    #[inline]
    pub(crate) fn decimal(self, coeff: &crate::Coeff, exp: i64) -> Conversion<u64> {
        if let crate::Small(m) = coeff {
            return self.nearest_decimal(limbs::unpair(*m), exp);
        }
        self.promoted(coeff, exp).nearest()
    }

    /// Round once, even when a long decimal has only a tiny nonzero tail.
    #[cfg(feature = "apd")]
    pub(crate) fn decimal_cut(self, coeff: &crate::Coeff, exp: i64) -> BinaryCut {
        if let crate::Small(m) = coeff {
            return self.words_cut(limbs::unpair(*m), exp);
        }
        self.promoted(coeff, exp)
    }

    /// Bound the number of fractional places needed for rounding.
    #[cfg(feature = "apd")]
    fn promoted(self, coeff: &crate::Coeff, mut exp: i64) -> BinaryCut {
        let digits = coeff.digits();
        let adjusted = exp + digits as i64 - 1;
        if adjusted < self.min_decimal {
            return Self::TINY;
        }
        if adjusted > self.max_decimal {
            return self.overflow();
        }
        // 2^3 < 10 < 2^4 gives a lower bound on the binary exponent.
        // From there up, all floats and their midpoints are multiples
        // of 2^limit, hence also of 10^limit for nonpositive limit.
        let lower = adjusted * if adjusted < 0 { 4 } else { 3 };
        let limit =
            (lower - i64::from(self.fraction) - 1).clamp(i64::from(self.midpoint_exponent()), 0);

        // Keep up to 76 digits plus one sticky digit in four limbs.
        // Replacing a nonzero tail by 1 at the next place leaves it
        // strictly between the same two grid points, preserving exactness.
        let cut = if adjusted - limit < 76 {
            (limit - exp).max(0)
        } else {
            0
        };
        if digits as i64 - cut <= 78 {
            let (words, lost) = coeff.binary_prefix::<4>(cut);
            if let Some(mut words) = words {
                let mut e = exp + cut;
                if lost {
                    words = limbs::scale(words, 10, 1).0;
                    e -= 1;
                }
                return self.words_cut(words, e);
            }
        }
        let (mut n, sticky) = if exp < limit {
            let (top, lost, _) = coeff.discard(limit - exp, false);
            exp = limit;
            (top.big(), lost)
        } else {
            (coeff.big(), false)
        };
        let power = crate::BigUint::from(5u8).pow(exp.unsigned_abs() as u32);
        let d = if exp < 0 {
            power
        } else {
            n *= power;
            crate::BigUint::from(1u8)
        };
        self.big_cut(n, d, exp as i32, sticky)
    }

    /// Divide only after aligning the leading bits. Large, nearly equal
    /// components can have a small quotient even when both exceed f64::MAX.
    #[cfg(feature = "apr")]
    pub(crate) fn big_ratio(
        self,
        n: crate::BigUint,
        d: crate::BigUint,
        exp: i32,
        sticky: bool,
    ) -> Conversion<u64> {
        self.big_cut(n, d, exp, sticky).nearest()
    }

    /// Preserve the midpoint comparison even when the magnitude is
    /// outside the finite range. A rational zero uses the bounded path.
    pub(crate) fn big_cut(
        self,
        mut n: crate::BigUint,
        mut d: crate::BigUint,
        exp: i32,
        sticky: bool,
    ) -> BinaryCut {
        use num_integer::Integer;

        let gap = n.bits() as i64 - d.bits() as i64;
        let e = gap + i64::from(exp);
        if e > i64::from(self.bias + 1) {
            return self.overflow();
        }
        if e < i64::from(self.midpoint_exponent()) {
            return Self::TINY;
        }
        let shift = self.shift(gap as i32);
        if shift >= 0 {
            n <<= shift as usize;
        } else {
            d <<= (-shift) as usize;
        }
        let (q, r) = n.div_rem(&d);
        self.cut(
            q.iter_u64_digits().next().unwrap_or(0),
            e as i32,
            sticky || r != crate::BigUint::ZERO,
        )
    }
}
