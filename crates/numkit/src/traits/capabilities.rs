//! Queries and rounding shared across representations.

use core::cmp::Ordering;

use crate::{
    Arithmetic, Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Convert,
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Kind, Numeric, Operand, Rounding, Scaled96, Scaled128, Scaled256, Status,
    bounded::Value, interchange::Decoded,
};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal};

/// Inspect a number without changing its precision.
pub trait Classify: Operand + PartialOrd + Sized {
    /// True for negative values, including negative zero where supported.
    fn is_sign_negative(&self) -> bool;
    /// True for numbers other than infinities and NaNs.
    fn is_finite(&self) -> bool;
    /// True for either infinity.
    fn is_infinite(&self) -> bool;
    /// True for quiet or signaling NaNs.
    fn is_nan(&self) -> bool;
    /// True for a signaling NaN.
    fn is_signaling(&self) -> bool;
    /// True for either sign of zero.
    fn is_zero(&self) -> bool;
    /// True for finite numbers with no fractional part.
    fn is_integer(&self) -> bool;
    /// Exponent of the least significant stored digit in the native radix.
    fn exponent(&self) -> i64;
    /// Number of coefficient digits, counting zero as one digit.
    fn precision(&self) -> usize;
    /// Exponent of the leading digit of a finite number.
    fn adjusted(&self) -> i64 {
        self.exponent() + self.precision() as i64 - 1
    }

    /// Whether two values have equal exponents or are both infinities or both NaNs.
    fn same_quantum(&self, other: &Self) -> bool {
        if self.is_finite() {
            other.is_finite() && self.exponent() == other.exponent()
        } else {
            (self.is_nan() && other.is_nan()) || (self.is_infinite() && other.is_infinite())
        }
    }

    /// Order representations, distinguishing signs, quantum and diagnostic digits.
    fn total_cmp(&self, other: &Self) -> Ordering;
    /// Order representations ignoring the signs.
    fn total_cmp_abs(&self, other: &Self) -> Ordering;
}

/// Rounding in the native radix or to a whole number.
pub trait Round: Classify {
    /// Round to `scale` fractional places. Negative scales select positive
    /// powers of the radix. A fixed scale retains its storage quantum,
    /// so rounding to whole units can still leave fractional zeros.
    ///
    /// # Errors
    ///
    /// Fixed-point values reject a result outside the coefficient range.
    /// Floating formats return NaN for an impossible quantum.
    ///
    /// ```
    /// use numkit::{Round, Fixed64, Rounding, dec};
    ///
    /// let amount = dec!(12.55 as Fixed64<2>);
    /// let whole = Round::try_quantize(&amount, 0, Rounding::HalfEven)?;
    /// assert_eq!(whole.to_string(), "13.00");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_quantize(&self, scale: i64, mode: Rounding) -> Result<Self, ConversionError>;

    /// Multiply by `radix^power`, rounding only at the destination.
    /// A negative power moves the point left and can put significant
    /// digits below the smallest unit of a fixed scale.
    ///
    /// # Errors
    ///
    /// Fixed-point results must fit the coefficient and storage scale.
    ///
    /// ```
    /// use numkit::{Round, Fixed64, Rounding, dec};
    ///
    /// let x = dec!(1.25 as Fixed64<2>);
    /// let tenth = Round::try_scaleb(&x, -1, Rounding::HalfEven)?;
    /// assert_eq!(tenth.raw(), 12);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_scaleb(&self, power: i32, mode: Rounding) -> Result<Self, ConversionError>;

    /// Round to a whole number in the requested direction, retaining
    /// the operand type. The default tie rule chooses the even integer.
    ///
    /// # Errors
    ///
    /// The rounded integer may exceed the fixed-point range.
    ///
    /// ```
    /// use numkit::{Round, Fixed64, Rounding, dec};
    ///
    /// let x = dec!(-2.50 as Fixed64<2>);
    /// assert_eq!(Round::try_round_to_int(&x, Rounding::HalfEven)?.raw(), -200);
    /// assert_eq!(Round::try_round_to_int(&x, Rounding::HalfUp)?.raw(), -300);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_round_to_int(&self, mode: Rounding) -> Result<Self, ConversionError>;

    /// Return the greatest integer at most this value. For negative
    /// fractions this rounds away from zero.
    ///
    /// # Errors
    ///
    /// The integer may be below the fixed-point minimum.
    ///
    /// ```
    /// use numkit::{Round, Fixed64, dec};
    ///
    /// let x = dec!(-1.25 as Fixed64<2>);
    /// assert_eq!(Round::try_floor(&x)?.raw(), -200);
    /// assert_eq!(Round::try_trunc(&x)?.raw(), -100);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_floor(&self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Rounding::Floor)
    }

    /// Return the least integer at least this value. For positive
    /// fractions this rounds away from zero.
    ///
    /// # Errors
    ///
    /// The integer may exceed the fixed-point maximum.
    ///
    /// ```
    /// use numkit::{Round, Fixed64, dec};
    ///
    /// let x = dec!(1.25 as Fixed64<2>);
    /// assert_eq!(Round::try_ceil(&x)?.raw(), 200);
    /// assert_eq!(Round::try_ceil(&dec!(-1.25 as Fixed64<2>))?.raw(), -100);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_ceil(&self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Rounding::Ceiling)
    }

    /// Discard the fractional part toward zero. For finite inputs this
    /// agrees with [`Self::try_floor`] on positive values and
    /// [`Self::try_ceil`] on negative values.
    ///
    /// # Errors
    ///
    /// Propagates errors from the destination's integral conversion.
    ///
    /// ```
    /// use numkit::{Round, Fixed64, dec};
    ///
    /// for x in [dec!(-1.99 as Fixed64<2>), dec!(1.99 as Fixed64<2>)] {
    ///     assert_eq!(Round::try_trunc(&x)?.raw(), x.raw().signum() * 100);
    /// }
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_trunc(&self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Rounding::Down)
    }
}

/// Adjacent representable floating-point numbers. Arbitrary precision
/// uses the default context. Use a context directly for other precisions.
pub trait Neighbors: Round {
    /// Next value toward positive infinity.
    fn next_up(&self) -> Self;
    /// Next value toward negative infinity.
    fn next_down(&self) -> Self;
    /// Step toward the target, copying its sign on numerical equality.
    fn next_toward(&self, target: &Self) -> Self;
}

/// Native storage and canonical interchange for IEEE decimal words.
///
/// The native byte and bit methods preserve all encodings, even redundant
/// ones. Explicit BID and DPD methods return canonical encodings. This
/// trait is sealed so equal word types imply equal precision and range.
///
/// ```
/// use numkit::{Bid64, DecimalEncoding, Dpd64};
///
/// fn wire<T: DecimalEncoding>(x: T) -> T::Bits {
///     x.to_dpd_bits()
/// }
/// assert_eq!(wire(Bid64::ONE), wire(Dpd64::ONE));
/// ```
pub trait DecimalEncoding: crate::interchange::Sealed + Copy {
    /// Native unsigned interchange word.
    type Bits: Copy + Eq;
    /// Byte array the same size as the interchange word.
    type Bytes: Copy + Eq + AsRef<[u8]> + for<'a> TryFrom<&'a [u8]>;
    /// Construct from native bits, preserving redundant encodings.
    fn from_bits(bits: Self::Bits) -> Self;
    /// Return the original native word.
    fn to_bits(self) -> Self::Bits;
    /// Read a big-endian native word.
    fn from_be_bytes(bytes: Self::Bytes) -> Self;
    /// Return the native word in big-endian order.
    fn to_be_bytes(self) -> Self::Bytes;
    /// Read a little-endian native word.
    fn from_le_bytes(bytes: Self::Bytes) -> Self;
    /// Return the native word in little-endian order.
    fn to_le_bytes(self) -> Self::Bytes;
    /// Decode a BID word and canonicalize it.
    fn from_bid_bits(bits: Self::Bits) -> Self;
    /// Encode as canonical BID.
    fn to_bid_bits(self) -> Self::Bits;
    /// Decode a DPD word and canonicalize it.
    fn from_dpd_bits(bits: Self::Bits) -> Self;
    /// Encode as canonical DPD.
    fn to_dpd_bits(self) -> Self::Bits;
    /// Remove redundant encodings, preserving sign and quantum.
    fn canonical(self) -> Self;
    /// True if the native word already has its canonical encoding.
    fn is_canonical(self) -> bool;
}

/// Arithmetic with explicit IEEE rounding and conditions. Operands can
/// use either encoding of the same width. The receiver determines the
/// result encoding. Each operand is decoded directly into the shared kernel.
///
/// ```
/// use numkit::{Bid64, DecimalInterchange, Rounding, Status};
///
/// fn divide<T: DecimalInterchange>(x: T, y: T) -> (T, Status) {
///     x.div_round(y, Rounding::Floor)
/// }
/// let (_, flags) = divide(Bid64::ONE, Bid64::ZERO);
/// assert_eq!(flags, Status::DIVISION_BY_ZERO);
/// ```
pub trait DecimalInterchange:
    Neighbors + Arithmetic + Convert + DecimalEncoding + crate::Fused
{
    /// Number of significant decimal digits.
    const DIGITS: usize;
    /// Minimum normal adjusted exponent.
    const EMIN: i64;
    /// Maximum finite adjusted exponent.
    const EMAX: i64;
    /// Largest canonical finite coefficient.
    const MAX_COEFFICIENT: Self::Bits;
    /// Largest unsigned NaN diagnostic, with one fewer digit than [Self::DIGITS].
    const MAX_PAYLOAD: Self::Bits;
    /// Positive zero with exponent zero.
    const ZERO: Self;
    /// One with exponent zero.
    const ONE: Self;
    /// Most negative finite value.
    const MIN: Self;
    /// Largest finite value.
    const MAX: Self;
    /// Distance from one to its successor.
    const EPSILON: Self;
    /// Least positive normal number.
    const MIN_POSITIVE: Self;
    /// Least positive subnormal number.
    const MIN_POSITIVE_SUBNORMAL: Self;
    /// Positive infinity.
    const INFINITY: Self;
    /// Negative infinity.
    const NEG_INFINITY: Self;
    /// Quiet NaN.
    const NAN: Self;
    /// Signaling NaN.
    const SNAN: Self;
    /// Unsigned diagnostic integer for either kind of NaN, otherwise `None`.
    fn payload(self) -> Option<Self::Bits>;
    /// Replace a NaN diagnostic, retaining the sign and signaling bit.
    ///
    /// ```
    /// use numkit::{ConversionError, DecimalInterchange, Dpd64};
    /// fn diagnostic<T: DecimalInterchange>() -> Result<T, ConversionError> {
    ///     T::SNAN.with_payload(T::MAX_PAYLOAD)
    /// }
    /// assert_eq!(diagnostic::<Dpd64>()?.payload(), Some(999_999_999_999_999));
    /// # Ok::<(), ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects non-NaNs and payloads above [Self::MAX_PAYLOAD].
    fn with_payload(self, payload: Self::Bits) -> Result<Self, ConversionError>;
    /// True for a nonzero finite number whose adjusted exponent is at least
    /// [`Self::EMIN`].
    fn is_normal(&self) -> bool {
        self.is_finite() && !self.is_zero() && self.adjusted() >= Self::EMIN
    }
    /// True for a nonzero finite number whose adjusted exponent is below
    /// [`Self::EMIN`].
    fn is_subnormal(&self) -> bool {
        self.is_finite() && !self.is_zero() && self.adjusted() < Self::EMIN
    }
    /// Name one of the ten classes defined by the General Decimal Arithmetic
    /// specification. The sign of a NaN is ignored.
    ///
    /// ```
    /// use numkit::{Bid64, DecimalInterchange};
    /// assert_eq!(Bid64::ONE.class(), "+Normal");
    /// assert_eq!((-Bid64::MIN_POSITIVE_SUBNORMAL).class(), "-Subnormal");
    /// ```
    fn class(&self) -> &'static str {
        let names = if self.is_signaling() {
            return "sNaN";
        } else if self.is_nan() {
            return "NaN";
        } else if self.is_infinite() {
            ["+Infinity", "-Infinity"]
        } else if self.is_zero() {
            ["+Zero", "-Zero"]
        } else if self.is_subnormal() {
            ["+Subnormal", "-Subnormal"]
        } else {
            ["+Normal", "-Normal"]
        };
        let [positive, negative] = names;
        if self.is_sign_negative() {
            negative
        } else {
            positive
        }
    }
    /// Round to this format, returning the IEEE conditions raised.
    ///
    /// # Errors
    ///
    /// Rejects an operand with no usable representation.
    fn try_from_with_status(
        x: &impl Operand,
        mode: Rounding,
    ) -> Result<(Self, Status), ConversionError>;
    /// Parse with an explicit rounding mode and observable flags.
    ///
    /// # Errors
    ///
    /// Rejects malformed input and oversized payloads.
    fn parse_round(s: &str, mode: Rounding) -> Result<(Self, Status), crate::ParseError>;
    /// Parse an exact numerical value.
    ///
    /// # Errors
    ///
    /// Rejects invalid input, overflow and inexact values.
    fn parse_exact(s: &str) -> Result<Self, ConversionError>;
    /// Parse while preserving both value and exponent.
    ///
    /// # Errors
    ///
    /// Also rejects exact adjustments to the exponent.
    fn parse_quantum(s: &str) -> Result<Self, ConversionError>;
    /// Addition with rounding and flags.
    fn add_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Subtraction with rounding and flags.
    fn sub_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Multiplication with rounding and flags.
    fn mul_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Division with rounding and flags.
    fn div_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Compute `self * factor / divisor` with a single rounding and flags.
    fn mul_div_round(
        self,
        factor: impl DecimalEncoding<Bits = Self::Bits>,
        divisor: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Truncating remainder with flags.
    fn rem_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Round to a multiple of a finite positive step. Prefer the step's
    /// exponent and preserve the input sign, including for zero. A change
    /// in value raises `INEXACT` and `ROUNDED`. Discarding only trailing
    /// zeros raises `ROUNDED`. An invalid step, infinite input or multiple
    /// that cannot fit exactly raises `INVALID_OPERATION` and yields NaN.
    /// NaNs propagate as in other arithmetic.
    fn round_to_increment_round(
        self,
        step: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status) {
        let mut ctx = crate::InterchangeContext::new(mode);
        let z = ctx.round_to_increment(self, step);
        (z, ctx.status())
    }
    /// Square root with rounding and flags.
    fn sqrt_round(self, mode: Rounding) -> (Self, Status);
    /// Lower regularized beta tail at self with flags. Requires self
    /// in `[0, 1]` and finite positive shapes. Outside exact paths, both
    /// shapes must be between 10⁻¹⁶ and 64 inclusive.
    fn regularized_beta_round(
        self,
        a: impl DecimalEncoding<Bits = Self::Bits>,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Upper regularized beta tail at self with flags. Requires self
    /// in `[0, 1]` and finite positive shapes. Outside exact paths, both
    /// shapes must be between 10⁻¹⁶ and 64 inclusive.
    fn regularized_beta_complement_round(
        self,
        a: impl DecimalEncoding<Bits = Self::Bits>,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Lower regularized incomplete gamma P(self, x) with flags.
    /// Shape must be finite and positive, and x nonnegative. At finite
    /// positive x, shape outside 10⁻¹⁶ through 256 or unresolved rounding
    /// gives a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    fn gamma_p_round(
        self,
        x: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Upper regularized incomplete gamma Q(self, x) with flags.
    /// The domain and shape limit match [`Self::gamma_p_round`].
    fn gamma_q_round(
        self,
        x: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Return Γ′(x)/Γ(x) with directed rounding and status.
    /// Signed zeros signal division by zero. Negative integers and
    /// negative infinity are invalid.
    fn digamma_round(self, mode: Rounding) -> (Self, Status);
    /// Return (ln|Γ(x)|, sign Γ(x)) with directed rounding and status.
    /// The sign is zero only for a NaN. Signed zeros signal division by
    /// zero. Negative integers and negative infinity are invalid.
    fn log_gamma_round(self, mode: Rounding) -> ((Self, i8), Status);
    /// General Decimal Arithmetic power with either encoding of the exponent.
    fn pow_round(
        self,
        y: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// IEEE 754 powr, exp(y ln x), with either encoding of the exponent.
    /// Negative nonzero bases, ±0^±0, +∞^±0 and 1^±∞ signal invalid operation.
    fn powr_round(
        self,
        y: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Real rational power, rounded once. Negative nonzero bases require
    /// an odd reduced denominator. A zero denominator and 0^0 are invalid.
    fn pow_ratio_round(self, numerator: i32, denominator: u32, mode: Rounding) -> (Self, Status);
    /// Real nth root with rounding and flags. Degree zero and even roots of
    /// negative nonzero numbers signal invalid operation.
    fn nth_root_round(self, n: u32, mode: Rounding) -> (Self, Status);
    /// Reciprocal of the real nth root, rounded once.
    fn recip_nth_root_round(self, n: u32, mode: Rounding) -> (Self, Status);
    /// IEEE 754 compound, (1 + self)^n. Rates below −1 signal invalid operation.
    fn compound_round(self, n: i32, mode: Rounding) -> (Self, Status);
    /// Compound increment (1 + self)^n − 1 with one rounding and flags.
    fn compound_m1_round(self, n: i32, mode: Rounding) -> (Self, Status);
    /// Fused multiply-add with rounding and flags.
    fn mul_add_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        c: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Compute `self * b + c * d` with one rounding and flags.
    fn mul_add_mul_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        c: impl DecimalEncoding<Bits = Self::Bits>,
        d: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Compute `self * b - c * d` with one rounding and flags.
    fn mul_sub_mul_round(
        self,
        b: impl DecimalEncoding<Bits = Self::Bits>,
        c: impl DecimalEncoding<Bits = Self::Bits>,
        d: impl DecimalEncoding<Bits = Self::Bits>,
        mode: Rounding,
    ) -> (Self, Status);
    /// Adjust the decimal exponent with rounding and flags.
    fn scaleb_round(self, power: i32, mode: Rounding) -> (Self, Status);
    /// Round to a fixed number of fractional places.
    fn quantize_round(self, scale: i64, mode: Rounding) -> (Self, Status);
    /// Round to a whole number with flags.
    fn round_to_int(self, mode: Rounding) -> (Self, Status);
}

/// Internal argument for the sealed destination kernel.
#[derive(Debug)]
pub struct FixedInput(pub(crate) Value);

/// Keep the bounded intermediate private while dispatching on the result type.
pub trait FixedDestination: Sized {
    /// Apply the destination's scale and coefficient limits exactly once.
    fn fit_fixed(input: FixedInput, mode: Rounding) -> Result<Self, ConversionError>;

    /// Most formats keep all digits of an inexact quotient. DotNetDecimal
    /// also strips trailing zeros beyond the preferred scale.
    fn fit_fixed_quotient(
        input: FixedInput,
        _preferred: i64,
        mode: Rounding,
    ) -> Result<Self, ConversionError> {
        Self::fit_fixed(input, mode)
    }
}

/// Operations for finite fixed-point numbers, including variable scale.
pub trait DecimalFixed: Round + Arithmetic + crate::Fused + Ord + Copy + FixedDestination {
    /// Number of fractional decimal places in this representation.
    fn scale(&self) -> i32;

    /// Fused multiply-add with explicit rounding.
    ///
    /// # Errors
    ///
    /// Rejects overflow after rounding.
    fn try_mul_add_round(
        &self,
        b: &Self,
        c: &Self,
        mode: Rounding,
    ) -> Result<Self, ConversionError>;

    /// Square root with explicit rounding.
    ///
    /// # Errors
    ///
    /// Rejects negative operands and overflow.
    fn try_sqrt_round(&self, mode: Rounding) -> Result<Self, ConversionError>;

    /// Multiply and round once.
    ///
    /// # Errors
    ///
    /// Rejects overflow.
    fn try_mul_round(&self, rhs: &Self, mode: Rounding) -> Result<Self, ConversionError>;

    /// Divide and round once.
    ///
    /// # Errors
    ///
    /// Rejects overflow and zero divisors.
    fn try_div_round(&self, rhs: &Self, mode: Rounding) -> Result<Self, ConversionError>;
}

impl crate::interchange::Fields {
    /// Test the coefficient alone.
    fn zero_coefficient(self) -> bool {
        self.coeff.is_zero()
    }
}
impl Decoded {
    /// Guarded fixed-point FMA before the destination scale is chosen.
    pub(crate) const fn product_plus(self, b: Self, c: Self, mode: Rounding) -> Value {
        Value::product(self, b).sum(c.wide(), matches!(mode, Rounding::Floor))
    }

    /// Test the coefficient alone.
    const fn zero_coefficient(self) -> bool {
        self.coeff == 0
    }
    /// Count significant digits, including a single zero.
    const fn precision(self) -> usize {
        if self.coeff == 0 {
            1
        } else {
            self.coeff.ilog10() as usize + 1
        }
    }

    /// Test divisibility by the denominator without expanding a large power of ten.
    const fn integer(self) -> bool {
        matches!(self.kind, Kind::Finite)
            && (self.coeff == 0
                || self.exp >= 0
                || (-self.exp <= 38 && self.coeff.is_multiple_of(10u128.pow((-self.exp) as u32))))
    }
}

/// Implement queries on the unpacked representation shared by all word types.
macro_rules! classify {
    ($t:ident $(<$s:ident>)?) => {
        impl$(<const $s: i16>)? $t$(<$s>)? {
            /// Number of coefficient or diagnostic digits. Zero has one digit.
            pub const fn precision(&self) -> usize { self.fields().precision() }
            /// Exponent of the least significant stored digit.
            pub const fn exponent(&self) -> i64 { self.fields().exp }
            /// Whether this value is finite with no fractional part.
            pub const fn is_integer(&self) -> bool { self.fields().integer() }
        }
        impl$(<const $s: i16>)? Classify for $t$(<$s>)? {
            fn is_sign_negative(&self) -> bool {
                self.fields().neg
            }

            fn is_finite(&self) -> bool {
                self.fields().kind == Kind::Finite
            }

            fn is_infinite(&self) -> bool {
                self.fields().kind == Kind::Infinite
            }

            fn is_nan(&self) -> bool {
                self.fields().kind >= Kind::Quiet
            }

            fn is_signaling(&self) -> bool {
                self.fields().kind == Kind::Signaling
            }

            fn is_zero(&self) -> bool {
                let x = self.fields();
                x.kind == Kind::Finite && x.zero_coefficient()
            }

            fn precision(&self) -> usize {
                Self::precision(self)
            }

            fn exponent(&self) -> i64 {
                Self::exponent(self)
            }

            fn is_integer(&self) -> bool {
                Self::is_integer(self)
            }

            fn total_cmp(&self, b: &Self) -> Ordering {
                Self::total_cmp(self, b)
            }

            fn total_cmp_abs(&self, b: &Self) -> Ordering {
                Self::total_cmp_abs(self, b)
            }
        }
    };
}

/// Share the IEEE kernels between concrete and generic calls.
macro_rules! floating {
    ($t:ident, $bits:ty) => {
        classify!($t);
        impl DecimalEncoding for $t {
            type Bits = $bits;
            type Bytes = [u8; size_of::<$bits>()];

            fn from_bits(bits: Self::Bits) -> Self {
                Self::from_bits(bits)
            }

            fn to_bits(self) -> Self::Bits {
                self.to_bits()
            }

            fn from_be_bytes(bytes: Self::Bytes) -> Self {
                Self::from_be_bytes(bytes)
            }

            fn to_be_bytes(self) -> Self::Bytes {
                self.to_be_bytes()
            }

            fn from_le_bytes(bytes: Self::Bytes) -> Self {
                Self::from_le_bytes(bytes)
            }

            fn to_le_bytes(self) -> Self::Bytes {
                self.to_le_bytes()
            }

            fn from_bid_bits(bits: Self::Bits) -> Self {
                Self::from_bid_bits(bits)
            }

            fn to_bid_bits(self) -> Self::Bits {
                self.to_bid_bits()
            }

            fn from_dpd_bits(bits: Self::Bits) -> Self {
                Self::from_dpd_bits(bits)
            }

            fn to_dpd_bits(self) -> Self::Bits {
                self.to_dpd_bits()
            }

            fn canonical(self) -> Self {
                self.canonical()
            }

            fn is_canonical(self) -> bool {
                self.is_canonical()
            }
        }

        impl DecimalInterchange for $t {
            const DIGITS: usize = $t::DIGITS;
            const EMIN: i64 = $t::EMIN;
            const EMAX: i64 = $t::EMAX;
            const MAX_COEFFICIENT: Self::Bits = $t::MAX_COEFFICIENT;
            const MAX_PAYLOAD: Self::Bits = $t::MAX_PAYLOAD;
            const ZERO: Self = $t::ZERO;
            const ONE: Self = $t::ONE;
            const MIN: Self = $t::MIN;
            const MAX: Self = $t::MAX;
            const EPSILON: Self = $t::EPSILON;
            const MIN_POSITIVE: Self = $t::MIN_POSITIVE;
            const MIN_POSITIVE_SUBNORMAL: Self = $t::MIN_POSITIVE_SUBNORMAL;
            const INFINITY: Self = $t::INFINITY;
            const NEG_INFINITY: Self = $t::NEG_INFINITY;
            const NAN: Self = $t::NAN;
            const SNAN: Self = $t::SNAN;

            fn payload(self) -> Option<Self::Bits> {
                self.payload()
            }
            fn with_payload(self, payload: Self::Bits) -> Result<Self, ConversionError> {
                self.with_payload(payload)
            }

            fn try_from_with_status(
                x: &impl Operand,
                mode: Rounding,
            ) -> Result<(Self, Status), ConversionError> {
                Self::try_from_with_status(x, mode)
            }

            fn parse_round(s: &str, mode: Rounding) -> Result<(Self, Status), crate::ParseError> {
                Self::parse_round(s, mode)
            }
            fn parse_exact(s: &str) -> Result<Self, ConversionError> {
                Self::parse_exact(s)
            }
            fn parse_quantum(s: &str) -> Result<Self, ConversionError> {
                Self::parse_quantum(s)
            }

            fn add_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.add_round(b, mode)
            }

            fn sub_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.sub_round(b, mode)
            }

            fn mul_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.mul_round(b, mode)
            }

            fn div_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.div_round(b, mode)
            }

            fn mul_div_round(
                self,
                factor: impl DecimalEncoding<Bits = Self::Bits>,
                divisor: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.mul_div_round(factor, divisor, mode)
            }

            fn rem_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.rem_round(b, mode)
            }

            fn pow_round(
                self,
                y: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.pow_round(Self::from_bid_bits(y.to_bid_bits()), mode)
            }

            fn powr_round(
                self,
                y: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.powr_round(Self::from_bid_bits(y.to_bid_bits()), mode)
            }

            fn regularized_beta_round(
                self,
                a: impl DecimalEncoding<Bits = Self::Bits>,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.regularized_beta_round(
                    Self::from_bid_bits(a.to_bid_bits()),
                    Self::from_bid_bits(b.to_bid_bits()),
                    mode,
                )
            }

            fn regularized_beta_complement_round(
                self,
                a: impl DecimalEncoding<Bits = Self::Bits>,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.regularized_beta_complement_round(
                    Self::from_bid_bits(a.to_bid_bits()),
                    Self::from_bid_bits(b.to_bid_bits()),
                    mode,
                )
            }

            fn gamma_p_round(
                self,
                x: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.gamma_p_round(Self::from_bid_bits(x.to_bid_bits()), mode)
            }

            fn gamma_q_round(
                self,
                x: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.gamma_q_round(Self::from_bid_bits(x.to_bid_bits()), mode)
            }

            fn digamma_round(self, mode: Rounding) -> (Self, Status) {
                self.digamma_round(mode)
            }

            fn log_gamma_round(self, mode: Rounding) -> ((Self, i8), Status) {
                self.log_gamma_round(mode)
            }

            fn sqrt_round(self, mode: Rounding) -> (Self, Status) {
                self.sqrt_round(mode)
            }

            fn pow_ratio_round(
                self,
                numerator: i32,
                denominator: u32,
                mode: Rounding,
            ) -> (Self, Status) {
                self.pow_ratio_round(numerator, denominator, mode)
            }

            fn nth_root_round(self, n: u32, mode: Rounding) -> (Self, Status) {
                self.nth_root_round(n, mode)
            }

            fn recip_nth_root_round(self, n: u32, mode: Rounding) -> (Self, Status) {
                self.recip_nth_root_round(n, mode)
            }

            fn compound_round(self, n: i32, mode: Rounding) -> (Self, Status) {
                self.compound_round(n, mode)
            }

            fn compound_m1_round(self, n: i32, mode: Rounding) -> (Self, Status) {
                self.compound_m1_round(n, mode)
            }

            fn mul_add_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                c: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.mul_add_round(b, c, mode)
            }

            fn mul_add_mul_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                c: impl DecimalEncoding<Bits = Self::Bits>,
                d: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.mul_add_mul_round(b, c, d, mode)
            }

            fn mul_sub_mul_round(
                self,
                b: impl DecimalEncoding<Bits = Self::Bits>,
                c: impl DecimalEncoding<Bits = Self::Bits>,
                d: impl DecimalEncoding<Bits = Self::Bits>,
                mode: Rounding,
            ) -> (Self, Status) {
                self.mul_sub_mul_round(b, c, d, mode)
            }

            fn scaleb_round(self, power: i32, mode: Rounding) -> (Self, Status) {
                self.scaleb_round(power, mode)
            }

            fn quantize_round(self, scale: i64, mode: Rounding) -> (Self, Status) {
                self.quantize_round(scale, mode)
            }

            fn round_to_int(self, mode: Rounding) -> (Self, Status) {
                self.round_to_int(mode)
            }
        }
        impl Neighbors for $t {
            fn next_up(&self) -> Self {
                Self::next_up(*self)
            }

            fn next_down(&self) -> Self {
                Self::next_down(*self)
            }

            fn next_toward(&self, b: &Self) -> Self {
                Self::next_toward(*self, *b)
            }
        }
    };
}

floating!(Bid32, u32);
floating!(Bid64, u64);
floating!(Bid96, crate::Bits96);
floating!(Bid128, u128);
floating!(Bid256, crate::Bits256);
floating!(Dpd32, u32);
floating!(Dpd64, u64);
floating!(Dpd96, crate::Bits96);
floating!(Dpd128, u128);
floating!(Dpd256, crate::Bits256);

/// Classification and checked operations on compact fixed-point types.
macro_rules! fixed {
    ($t:ident $(<$s:ident>)?, $mul:ident, $div:ident $(, $trim:ident)?) => {
        classify!($t$(<$s>)?);
        impl$(<const $s: i16>)? $t$(<$s>)? {
            /// Square root, rounded to nearest with ties to even.
            ///
            /// # Errors
            ///
            /// Rejects negative values and unrepresentable results.
            #[inline]
            pub const fn try_sqrt(&self) -> Result<Self, ConversionError> {
                self.try_sqrt_round(Rounding::HalfEven)
            }

            /// Square root in the requested rounding direction.
            ///
            /// # Errors
            ///
            /// Rejects negative values and unrepresentable results.
            pub const fn try_sqrt_round(&self, mode: Rounding) -> Result<Self, ConversionError> {
                self.rounded_root(mode)
            }
        }

        impl$(<const $s: i16>)? FixedDestination for $t$(<$s>)? {
            fn fit_fixed(input: FixedInput, mode: Rounding) -> Result<Self, ConversionError> {
                Self::fit(input.0, Some(mode))
            }

            $(
                fn fit_fixed_quotient(
                    input: FixedInput,
                    preferred: i64,
                    mode: Rounding,
                ) -> Result<Self, ConversionError> {
                    Self::fit_fixed(input, mode)?.$trim(preferred)
                }
            )?
        }

        impl$(<const $s: i16>)? DecimalFixed for $t$(<$s>)? {
            fn scale(&self) -> i32 {
                (-self.fields().exp) as i32
            }

            fn try_mul_add_round(
                &self,
                b: &Self,
                c: &Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                self.checked_mul_add(*b, *c, mode)
            }

            fn try_sqrt_round(&self, mode: Rounding) -> Result<Self, ConversionError> {
                Self::try_sqrt_round(self, mode)
            }

            fn try_mul_round(&self, b: &Self, mode: Rounding) -> Result<Self, ConversionError> {
                self.$mul(*b, mode)
            }

            fn try_div_round(&self, b: &Self, mode: Rounding) -> Result<Self, ConversionError> {
                self.$div(*b, mode)
            }
        }
    };
}

fixed!(Fixed32<S>, checked_mul, checked_div);
fixed!(Scaled96, checked_mul, checked_div);
fixed!(Scaled128, checked_mul, checked_div);
fixed!(Compact64, checked_mul, checked_div);
fixed!(Fixed64<S>, checked_mul, checked_div);
fixed!(Fixed96<S>, checked_mul, checked_div);
fixed!(Fixed128<S>, checked_mul, checked_div);
fixed!(
    DotNetDecimal,
    checked_mul_round,
    checked_div_round,
    trim_quotient
);

/// Delegate inspection to each arbitrary-precision representation.
#[cfg(feature = "alloc")]
macro_rules! classify {
    ($t:ty) => {
        impl Classify for $t {
            fn is_sign_negative(&self) -> bool {
                self.is_sign_negative()
            }

            fn is_finite(&self) -> bool {
                self.is_finite()
            }

            fn is_infinite(&self) -> bool {
                self.is_infinite()
            }

            fn is_nan(&self) -> bool {
                self.is_nan()
            }

            fn is_signaling(&self) -> bool {
                self.is_signaling()
            }

            fn is_zero(&self) -> bool {
                self.is_zero()
            }

            fn is_integer(&self) -> bool {
                self.is_integer()
            }

            fn exponent(&self) -> i64 {
                self.exponent()
            }

            fn precision(&self) -> usize {
                self.precision()
            }

            fn adjusted(&self) -> i64 {
                self.adjusted()
            }

            fn total_cmp(&self, other: &Self) -> Ordering {
                self.total_cmp(other)
            }

            fn total_cmp_abs(&self, other: &Self) -> Ordering {
                self.total_cmp_abs(other)
            }
        }
    };
}
#[cfg(feature = "alloc")]
classify!(Decimal);
#[cfg(feature = "alloc")]
classify!(crate::binary::Float);

#[cfg(feature = "alloc")]
impl Round for Decimal {
    fn try_scaleb(&self, power: i32, mode: Rounding) -> Result<Self, ConversionError> {
        let mut ctx = Context::UNLIMITED.with_rounding(mode);
        Ok(ctx.scaleb(self, &Decimal::from(power)))
    }

    fn try_quantize(&self, scale: i64, mode: Rounding) -> Result<Self, ConversionError> {
        let mut ctx = Context::UNLIMITED.with_rounding(mode);
        let value = ctx.quantize(self, scale);
        if self.is_finite() && !value.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok(value)
    }

    fn try_round_to_int(&self, mode: Rounding) -> Result<Self, ConversionError> {
        Ok(Context::DEFAULT.with_rounding(mode).round_to_int(self))
    }
}

#[cfg(feature = "alloc")]
impl Neighbors for Decimal {
    fn next_up(&self) -> Self {
        let mut ctx = Context::DEFAULT;
        ctx.next_plus(self)
    }

    fn next_down(&self) -> Self {
        let mut ctx = Context::DEFAULT;
        ctx.next_minus(self)
    }

    fn next_toward(&self, b: &Self) -> Self {
        let mut ctx = Context::DEFAULT;
        ctx.next_toward(self, b)
    }
}

impl<const S: i16> Fixed256<S> {
    /// Both operands have the same scale.
    fn cmp_abs(self, b: Self) -> Ordering {
        self.fields().m.cmp(&b.fields().m)
    }
}
/// Both wide representations use full-width terms throughout.
macro_rules! wide_fixed {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $s: i16),+>)? $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Number of coefficient digits. Zero has one digit.
            pub const fn precision(&self) -> usize { crate::bounded::digits(self.fields().m) as usize }
            /// Exponent of the least significant stored digit.
            pub const fn exponent(&self) -> i64 { self.fields().e }
            /// Whether the value has no fractional part.
            pub const fn is_integer(&self) -> bool {
                let v = self.fields();
                v.e >= 0 || !v.cut(-v.e).1
            }
        }
        impl$(<$(const $s: i16),+>)? Classify for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn is_sign_negative(&self) -> bool {
                Self::is_sign_negative(*self)
            }

            fn is_finite(&self) -> bool {
                true
            }

            fn is_infinite(&self) -> bool {
                false
            }

            fn is_nan(&self) -> bool {
                false
            }

            fn is_signaling(&self) -> bool {
                false
            }

            fn is_zero(&self) -> bool {
                *self == Self::ZERO
            }

            fn is_integer(&self) -> bool {
                Self::is_integer(self)
            }

            fn exponent(&self) -> i64 {
                Self::exponent(self)
            }

            fn precision(&self) -> usize {
                Self::precision(self)
            }

            fn total_cmp(&self, other: &Self) -> Ordering {
                if self.fields().e != other.fields().e { return self.total_cmp(other); }
                self.cmp(other)
            }

            fn total_cmp_abs(&self, other: &Self) -> Ordering {
                if self.fields().e != other.fields().e { return self.total_cmp_abs(other); }
                self.cmp_abs(*other)
            }
        }

        impl$(<$(const $s: i16),+>)? $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Square root, rounded to nearest with ties to even.
            ///
            /// # Errors
            ///
            /// Rejects negative values and unrepresentable results.
            #[inline]
            pub const fn try_sqrt(&self) -> Result<Self, ConversionError> {
                self.try_sqrt_round(Rounding::HalfEven)
            }

            /// Square root in the requested rounding direction.
            ///
            /// # Errors
            ///
            /// Rejects negative values and unrepresentable results.
            pub const fn try_sqrt_round(&self, mode: Rounding) -> Result<Self, ConversionError> {
                self.rounded_root(mode)
            }
        }

        impl$(<$(const $s: i16),+>)? FixedDestination for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn fit_fixed(input: FixedInput, mode: Rounding) -> Result<Self, ConversionError> {
                Self::fit(input.0, Some(mode))
            }
        }

        impl$(<$(const $s: i16),+>)? DecimalFixed for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn scale(&self) -> i32 {
                (-self.fields().e) as i32
            }

            fn try_mul_round(&self, b: &Self, mode: Rounding) -> Result<Self, ConversionError> {
                self.checked_mul(*b, mode)
            }

            fn try_div_round(&self, b: &Self, mode: Rounding) -> Result<Self, ConversionError> {
                self.checked_div(*b, mode)
            }

            fn try_mul_add_round(
                &self,
                b: &Self,
                c: &Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                self.checked_mul_add(*b, *c, mode)
            }

            fn try_sqrt_round(&self, mode: Rounding) -> Result<Self, ConversionError> {
                Self::try_sqrt_round(self, mode)
            }
        }
    };
}
wide_fixed!(Fixed256<S>);
wide_fixed!(Numeric<P,S> where P);
wide_fixed!(Scaled256);
