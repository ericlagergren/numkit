//! Arithmetic across numeric representations.

#[cfg(feature = "alloc")]
use alloc::borrow::Cow;

use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Classify, Compact64, ConversionError, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Kind,
    Numeric, Round, Rounding, Scaled96, Scaled128, Scaled256, UFixed64, UFixed128, UFixed256,
    bounded::Value,
    elementary::{self, Output},
    fixed::UScaled128,
    interchange::Decoded,
};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal, binary::Float};

/// Keep the scale query internal even through a generic `T: Operand`
/// bound, which otherwise exposes methods of the private supertrait.
#[derive(Debug)]
pub struct BatchFormat;

/// Borrow a decimal without exposing its allocator to a kernel.
#[cfg(feature = "alloc")]
#[derive(Clone, Copy, Debug)]
pub struct DecimalRef<'a> {
    /// Sign bit, including for zeros and diagnostics.
    pub(crate) neg: bool,
    /// Finite, infinity or NaN.
    pub(crate) kind: Kind,
    /// Unbiased exponent.
    pub(crate) exp: i64,
    /// Stored decimal digits, without the sign.
    pub(crate) limbs: &'a [u64],
    /// Inline value when the coefficient fits.
    pub(crate) small: Option<u128>,
}

#[cfg(feature = "alloc")]
impl<'a> DecimalRef<'a> {
    /// A fixed or interchange coefficient fits in five radix-10^19 words.
    /// Repeated division needs no temporary binary or decimal heap storage.
    fn bounded(
        neg: bool,
        kind: Kind,
        exp: i64,
        mut binary: [u64; 4],
        buf: &'a mut [u64; 5],
    ) -> Self {
        let [lo, hi, a, b] = binary;
        let small = (a | b == 0).then_some(u128::from(lo) | (u128::from(hi) << 64));
        let mut n = 0;
        for slot in &mut *buf {
            let mut carry = 0u128;
            for word in binary.iter_mut().rev() {
                let v = (carry << 64) | u128::from(*word);
                *word = (v / u128::from(crate::DecimalUint::RADIX)) as u64;
                carry = v % u128::from(crate::DecimalUint::RADIX);
            }
            *slot = carry as u64;
            n += 1;
            if binary == [0; 4] {
                break;
            }
        }
        Self {
            neg,
            kind,
            exp,
            limbs: buf.split_at(n).0,
            small,
        }
    }
}

/// The number module is private. Only representations with a complete
/// conversion path in every supported feature set implement this trait.
pub trait SealedOperand {
    /// Scale for packed plain text when every row has the same fixed scale.
    /// Dynamic scales and scientific notation use the ordinary formatter.
    fn __numkit_batch_fixed_scale(_: BatchFormat) -> Option<i16>
    where
        Self: Sized,
    {
        None
    }
}

/// An operand for mixed arithmetic and conversions.
///
/// Borrowing a `Decimal` leaves even a heap-backed coefficient in
/// place. The compact types expand into a stack value. Use this trait
/// for mixed inputs when the caller chooses the result precision.
///
/// ```
/// # #[cfg(feature = "alloc")] {
/// use numkit::{Context, Decimal, Operand, Fixed64, d32};
///
/// fn norm(x: &impl Operand, y: &impl Operand) -> Decimal {
///     let mut ctx = Context::DECIMAL128;
///     ctx.hypot(x, y)
/// }
///
/// let a = Fixed64::<2>::from_raw(300);
/// let b = "4".parse::<d32>()?;
/// assert_eq!(norm(&a, &b), Decimal::from(5));
/// # }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// This trait is sealed. Downstream code can use it as a generic bound.
/// Convert a custom type into a supported representation before passing
/// it to numeric operations. An external implementation would have to
/// support both the core-only and allocating conversion paths.
///
/// ```compile_fail,E0277
/// # extern crate alloc;
/// struct External;
/// impl numkit::Operand for External {
///     # #[cfg(feature = "alloc")]
///     # fn as_decimal(&self) -> alloc::borrow::Cow<'_, numkit::Decimal> {
///     #     alloc::borrow::Cow::Owned(numkit::Decimal::ZERO)
///     # }
/// }
/// ```
pub trait Operand: SealedOperand {
    /// Full IEEE fields, including a diagnostic wider than u128.
    #[doc(hidden)]
    fn wide_word(&self) -> Option<crate::interchange::Fields> {
        None
    }

    /// Full-width finite coefficient when the compact representation is too small.
    #[doc(hidden)]
    fn extended(&self) -> Option<([u64; 4], i32)> {
        None
    }

    /// Provide the bounded representation when the coefficient is inline.
    #[doc(hidden)]
    fn bounded(&self) -> Option<Decoded> {
        None
    }

    #[cfg(feature = "alloc")]
    /// Borrow or expand exactly. A binary input whose expansion exceeds
    /// the conversion budget supplies a signaling NaN. Use [`Self::try_as_decimal`]
    /// to distinguish this case from an actual NaN.
    fn as_decimal(&self) -> Cow<'_, Decimal>;

    /// Copy a finite operand with an inline coefficient, without splitting
    /// it into decimal limbs.
    #[cfg(feature = "alloc")]
    #[doc(hidden)]
    fn inline_decimal(&self) -> Option<Decimal> {
        if self.extended().is_some() || self.wide_word().is_some() {
            return None;
        }
        let x = self.as_decimal();
        (x.is_finite() && matches!(x.coeff, crate::Small(_))).then(|| x.into_owned())
    }

    /// Borrow the decimal representation, converting other formats only if needed.
    #[cfg(feature = "alloc")]
    #[doc(hidden)]
    fn decimal_ref<'a>(&'a self, buf: &'a mut [u64; 5]) -> DecimalRef<'a> {
        if let Some((raw, scale)) = self.extended() {
            let v = Fixed256::<0>::from_raw(raw).fields();
            let [a, b, c, d, ..] = v.m.into_limbs();
            return DecimalRef::bounded(v.neg, Kind::Finite, -i64::from(scale), [a, b, c, d], buf);
        }
        if let Some(w) = self.wide_word() {
            return DecimalRef::bounded(w.neg, w.kind, w.exp, w.coeff.into_limbs(), buf);
        }
        // All remaining sealed formats have inline coefficients.
        let x = self.as_decimal();
        let mut tmp = [0; 3];
        let words = x.coeff.words(&mut tmp);
        let dst = buf.split_at_mut(words.len()).0;
        dst.copy_from_slice(words);
        DecimalRef {
            neg: x.neg,
            kind: x.kind,
            exp: x.exp,
            limbs: dst,
            small: match x.coeff {
                crate::Small(n) => Some(n),
                _ => None,
            },
        }
    }

    /// Storage for temporary values when the result type defaults to Global.
    #[cfg(has_allocator_api)]
    #[doc(hidden)]
    #[clippy::msrv = "1.100.0"]
    fn decimal_allocator(&self) -> Option<&dyn core::alloc::Allocator> {
        None
    }

    /// Expand exactly, reporting a binary exponent beyond the conversion budget.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for excessive expansions.
    #[cfg(feature = "alloc")]
    fn try_as_decimal(&self) -> Result<Cow<'_, Decimal>, ConversionError> {
        Ok(self.as_decimal())
    }

    /// Access a binary input without expanding it as a decimal.
    #[cfg(feature = "alloc")]
    #[doc(hidden)]
    fn as_binary(&self) -> Option<&Float> {
        None
    }
}

#[cfg(feature = "alloc")]
impl<#[cfg(has_allocator_api)] A: crate::DecimalAllocator> SealedOperand
    for allocated!(A, Decimal)
{
}

#[cfg(feature = "alloc")]
impl<#[cfg(has_allocator_api)] A: crate::DecimalAllocator> Operand for allocated!(A, Decimal) {
    fn bounded(&self) -> Option<Decoded> {
        Decoded::from_rounded(self)
    }

    #[inline]
    fn inline_decimal(&self) -> Option<Decimal> {
        match self.coeff {
            crate::Small(n) if self.is_finite() => {
                Some(Decimal::raw(self.neg, crate::Small(n), self.exp))
            }
            _ => None,
        }
    }

    fn decimal_ref<'a>(&'a self, buf: &'a mut [u64; 5]) -> DecimalRef<'a> {
        DecimalRef {
            neg: self.neg,
            kind: self.kind,
            exp: self.exp,
            limbs: self.coeff.words(buf),
            small: match self.coeff {
                crate::Small(n) => Some(n),
                _ => None,
            },
        }
    }

    #[cfg(has_allocator_api)]
    #[clippy::msrv = "1.100.0"]
    fn decimal_allocator(&self) -> Option<&dyn core::alloc::Allocator> {
        if A::global(self).is_some() {
            None
        } else {
            Some(self.allocator())
        }
    }

    #[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
    fn as_decimal(&self) -> Cow<'_, Decimal> {
        #[cfg(has_allocator_api)]
        {
            match A::global(self) {
                Some(value) => Cow::Borrowed(value),
                None => Cow::Owned(self.clone_in(crate::allocator::Global)),
            }
        }
        #[cfg(not(has_allocator_api))]
        Cow::Borrowed(self)
    }
}

/// Declare the fallible math methods on the public trait.
macro_rules! functions {
    ($($(#[$doc:meta])* $method:ident $(($rhs:ident))?;)*) => {
        $(
            $(#[$doc])*
            ///
            /// # Errors
            ///
            /// A fixed-point destination rejects nonfinite results and
            /// magnitudes that cannot fit after rounding.
            fn $method(&self, $($rhs: &Self,)?) -> Result<Self, ConversionError>;
        )*
    };
}

/// Convenience bound for the full common API. Prefer a narrower trait
/// when an algorithm needs only one group of operations. On concrete
/// types, import the trait that defines the method.
///
/// IEEE results use the format precision and nearest-even rounding.
/// Infinities and NaNs are valid floating-point results. Call the
/// methods on `Context` or `binary::Context` directly to choose the
/// precision and inspect arithmetic conditions.
///
/// Fixed-point arithmetic checks overflow and division by zero.
/// Multiplication and division use nearest-even rounding. The math
/// functions evaluate with extra digits before rounding to the target
/// scale. Guard digits do not guarantee correct rounding near a tie.
///
/// ```
/// use numkit::{ConversionError, Math, Fixed64, d64};
///
/// fn diagonal<T: Math>(a: &T, b: &T) -> Result<T, ConversionError> {
///     a.try_hypot(b)
/// }
///
/// type Cents = Fixed64<2>;
/// let x = Cents::from_raw(300);
/// let y = Cents::from_raw(400);
/// assert_eq!(diagonal(&x, &y)?.raw(), 500);
/// assert_eq!(diagonal(&d64::ONE, &d64::ZERO)?, d64::ONE);
/// # Ok::<(), ConversionError>(())
/// ```
pub trait Math:
    Convert
    + Arithmetic
    + crate::Fused
    + crate::DivRem
    + crate::Inspect
    + crate::Decompose
    + crate::Fraction
    + crate::PolynomialRoot
    + crate::PolynomialEval
    + crate::Spacing
    + crate::Integrate
    + crate::Interpolate
    + crate::QuantileMethods
    + crate::WeightedQuantile
    + crate::Mean
    + crate::WeightedMean
    + Special
    + crate::Moments
    + crate::Norm
    + Roots
    + Exp
    + Trig
    + Hyperbolic
    + Round
{
}
impl<T> Math for T where
    T: Convert
        + Arithmetic
        + crate::Fused
        + crate::DivRem
        + crate::Inspect
        + crate::Decompose
        + crate::Fraction
        + crate::PolynomialRoot
        + crate::PolynomialEval
        + crate::Spacing
        + crate::Integrate
        + crate::Interpolate
        + crate::QuantileMethods
        + crate::WeightedQuantile
        + crate::Mean
        + crate::WeightedMean
        + Special
        + crate::Moments
        + crate::Norm
        + Roots
        + Exp
        + Trig
        + Hyperbolic
        + Round
{
}

/// Exact and rounded conversion from any supported representation.
pub trait Convert: Operand + Sized {
    /// Round to the nearest binary32 value, breaking ties to even.
    /// Signed zeros and infinities are exact.
    /// NaNs always yield [`crate::Conversion::Inexact`].
    fn to_f32(&self) -> crate::Conversion<f32>;

    /// Round to the nearest binary64 value, breaking ties to even.
    /// Signed zeros and infinities are exact.
    /// NaNs always yield [`crate::Conversion::Inexact`].
    fn to_f64(&self) -> crate::Conversion<f64>;

    /// Convert an operand without changing its numerical value.
    ///
    /// The destination may use a different scale. Signed fixed-point
    /// coefficients have just one zero. IEEE conversions canonicalize
    /// redundant encodings.
    ///
    /// # Errors
    ///
    /// Rejects overflow, inexact conversion, unsupported special values
    /// and NaN payloads too wide for the destination.
    ///
    /// ```
    /// use numkit::{ConversionError, Convert, Fixed64, d32};
    ///
    /// let x = "1.25".parse::<d32>()?;
    /// assert_eq!(Fixed64::<2>::try_from_exact(&x)?.raw(), 125);
    /// assert_eq!(Fixed64::<1>::try_from_exact(&x), Err(ConversionError::Inexact));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from_exact(x: &impl Operand) -> Result<Self, ConversionError>;

    /// Round once to the destination precision and scale. IEEE destinations
    /// preserve signaling NaNs and keep the low digits of oversized payloads.
    /// The `Decimal` destination preserves the input exactly. The binary
    /// destination uses the default precision of 53 bits.
    ///
    /// # Errors
    ///
    /// Fixed-point types reject nonfinite inputs and overflow. An operand
    /// must provide a representation available in the current build.
    ///
    /// ```
    /// use numkit::{Convert, Dpd64, Fixed64, Rounding};
    ///
    /// let price = "1.245".parse::<Dpd64>()?;
    /// let cents = Fixed64::<2>::try_from_rounded(&price, Rounding::HalfEven)?;
    /// assert_eq!(cents.raw(), 124);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from_rounded(x: &impl Operand, mode: Rounding) -> Result<Self, ConversionError>;
}

/// Checked arithmetic with the same representation for inputs and output.
/// Floating formats can return infinities and NaNs inside `Ok`.
/// Fixed-scale products and quotients use ties to even.
///
/// With `alloc`, the arbitrary-precision `Decimal` uses exact basic
/// arithmetic up to the library limits, except that division rounds to
/// 16 significant digits. Use a `Context` to choose a different precision.
pub trait Arithmetic: Classify + Clone {
    /// Return the magnitude without rounding or quieting signaling NaNs.
    /// Both signs of zero give positive zero.
    ///
    /// # Errors
    ///
    /// Signed fixed-point types reject the minimum coefficient.
    ///
    /// ```
    /// use numkit::{ConversionError, Arithmetic, Fixed32, d64};
    ///
    /// assert!(!(-d64::ZERO).try_abs()?.is_sign_negative());
    /// assert_eq!(Fixed32::<2>::MIN.try_abs(), Err(ConversionError::Range));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_abs(&self) -> Result<Self, ConversionError> {
        if self.is_sign_negative() {
            self.try_neg()
        } else {
            Ok(self.clone())
        }
    }

    /// Keep the magnitude of `self` and take the sign bit of `other`.
    /// A floating-point negative zero can supply a negative sign.
    ///
    /// # Errors
    ///
    /// A signed fixed-point minimum has no positive counterpart.
    ///
    /// ```
    /// use numkit::{Arithmetic, d64};
    ///
    /// assert_eq!(d64::ONE.try_copy_sign(&-d64::ZERO)?, -d64::ONE);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_copy_sign(&self, other: &Self) -> Result<Self, ConversionError> {
        if self.is_sign_negative() == other.is_sign_negative() {
            Ok(self.clone())
        } else {
            self.try_neg()
        }
    }

    /// Reverse the sign without rounding. For floating-point values
    /// this also reverses the sign of zero, infinity and NaNs.
    ///
    /// # Errors
    ///
    /// Signed fixed-point types reject the minimum coefficient.
    ///
    /// ```
    /// use numkit::{ConversionError, Arithmetic, Fixed64};
    ///
    /// let credit = Fixed64::<2>::from_raw(125);
    /// assert_eq!(credit.try_neg()?.raw(), -125);
    /// assert_eq!(Fixed64::<2>::MIN.try_neg(), Err(ConversionError::Range));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_neg(&self) -> Result<Self, ConversionError>;

    /// Add `rhs` to `self`. At a fixed scale the sum is exact if it fits.
    /// IEEE formats round to the nearest representable value, ties to even.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on fixed-point overflow.
    ///
    /// ```
    /// use numkit::{ConversionError, Arithmetic, Fixed64};
    ///
    /// let cent = Fixed64::<2>::from_raw(1);
    /// assert_eq!(cent.try_add(&cent)?.raw(), 2);
    /// assert_eq!(Fixed64::MAX.try_add(&cent), Err(ConversionError::Range));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_add(&self, rhs: &Self) -> Result<Self, ConversionError>;

    /// Subtract `rhs` from `self`. Direct subtraction can succeed even
    /// when negating `rhs` first would overflow.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on fixed-point overflow.
    ///
    /// ```
    /// use numkit::{Arithmetic, Fixed32};
    ///
    /// let min = Fixed32::<0>::MIN;
    /// assert_eq!(min.try_sub(&min)?, Fixed32::ZERO);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_sub(&self, rhs: &Self) -> Result<Self, ConversionError>;

    /// Multiply and round the product to the destination, ties to even.
    /// Use [`Self::try_mul_add`] to defer rounding until after an addition.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on fixed-point overflow.
    ///
    /// ```
    /// use numkit::{Arithmetic, Fixed64};
    ///
    /// let half = Fixed64::<2>::from_raw(50);
    /// let price = Fixed64::<2>::from_raw(125);
    /// assert_eq!(price.try_mul(&half)?.raw(), 62); // 0.625 rounds to 0.62
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_mul(&self, rhs: &Self) -> Result<Self, ConversionError>;

    /// Divide `self` by `rhs`, rounding to nearest with ties to even.
    /// The result has the same type as the operands. IEEE formats can
    /// return an infinity or a NaN inside `Ok`.
    ///
    /// # Errors
    ///
    /// Fixed-point types reject zero divisors and overflow.
    ///
    /// ```
    /// use numkit::{ConversionError, Arithmetic, Fixed64, d64};
    ///
    /// let dollar = Fixed64::<2>::from_raw(100);
    /// assert_eq!(dollar.try_div(&Fixed64::from_raw(300))?.raw(), 33);
    /// assert_eq!(dollar.try_div(&Fixed64::ZERO), Err(ConversionError::DivisionByZero));
    /// assert_eq!(d64::ONE.try_div(&d64::ZERO)?, d64::INFINITY);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_div(&self, rhs: &Self) -> Result<Self, ConversionError>;

    /// Return the remainder after truncating the quotient toward zero.
    /// For finite inputs a nonzero remainder has the dividend's sign.
    /// Use [`crate::DivRem::try_rem_euclid`] for a nonnegative result.
    ///
    /// # Errors
    ///
    /// Fixed-point types reject zero divisors.
    ///
    /// ```
    /// use numkit::{Arithmetic, DivRem, Fixed64};
    ///
    /// let debt = Fixed64::<2>::from_raw(-105);
    /// let quarter = Fixed64::from_raw(25);
    /// assert_eq!(debt.try_rem(&quarter)?.raw(), -5);
    /// assert_eq!(debt.try_rem_euclid(&quarter)?.raw(), 20);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_rem(&self, rhs: &Self) -> Result<Self, ConversionError>;

    /// Compute `self × b + c`, rounding only the final sum.
    /// Rounding the product first can change which side of a tie wins.
    ///
    /// # Errors
    ///
    /// A fixed-point result outside the coefficient range returns
    /// [`ConversionError::Range`].
    ///
    /// ```
    /// use numkit::{Arithmetic, Fixed64};
    ///
    /// let cent = Fixed64::<2>::from_raw(1);
    /// let half = Fixed64::from_raw(50);
    /// assert_eq!(cent.try_mul(&half)?.try_add(&cent)?.raw(), 1);
    /// assert_eq!(cent.try_mul_add(&half, &cent)?.raw(), 2); // 1.5 cents
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_mul_add(&self, b: &Self, c: &Self) -> Result<Self, ConversionError>;
}

/// Roots and Euclidean norms.
pub trait Roots: Sized {
    /// Return the length of the vector `(self, y, z)`. Round once after
    /// taking the square root of the sum of all three squares.
    ///
    /// # Errors
    ///
    /// A fixed-point result can exceed the coefficient range.
    ///
    /// ```
    /// use numkit::{Roots, Fixed64};
    ///
    /// let [x, y, z] = [2, 3, 6].map(Fixed64::<0>::from_raw);
    /// assert_eq!(Roots::try_hypot3(&x, &y, &z)?.raw(), 7);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_hypot3(&self, y: &Self, z: &Self) -> Result<Self, ConversionError>;

    functions! {
        /// Return the principal square root. A negative finite input gives
        /// a NaN on floating-point types and an error on fixed-point types.
        ///
        /// ```
        /// use numkit::{Roots, Fixed64, d64};
        ///
        /// let x = Fixed64::<2>::from_raw(225);
        /// assert_eq!(Roots::try_sqrt(&x)?.raw(), 150);
        /// assert!(Roots::try_sqrt(&-d64::ONE)?.is_nan());
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_sqrt;
        /// Return the real cube root, retaining the sign of the input.
        /// This also works for negative values.
        ///
        /// ```
        /// use numkit::{Roots, d64, dec};
        ///
        /// assert_eq!(Roots::try_cbrt(&dec!(-8 as d64))?, dec!(-2 as d64));
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_cbrt;
        /// Return the length of the vector `(self, other)`. The intermediate
        /// squares need not fit the destination if the length does.
        ///
        /// ```
        /// use numkit::{Roots, Fixed32};
        ///
        /// let [x, y] = [60_000, 80_000].map(Fixed32::<0>::from_raw);
        /// assert_eq!(Roots::try_hypot(&x, &y)?.raw(), 100_000);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_hypot(other);
    }
}

/// Exponentials, logarithms and powers. The IEEE exponential and
/// fixed-base logarithm methods return [`ConversionError::Range`] if
/// the available precision cannot settle the rounding.
pub trait Exp: Sized {
    /// Return Euler's number e, the base of the natural logarithm.
    /// A fixed scale determines how many fractional digits are kept.
    ///
    /// # Errors
    ///
    /// A fixed-point scale may leave too few integer digits to hold e.
    ///
    /// ```
    /// use numkit::{Exp, Fixed64};
    ///
    /// let e: Fixed64<4> = Exp::try_e()?;
    /// assert_eq!(e.to_string(), "2.7183");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_e() -> Result<Self, ConversionError>;

    /// Raise `self` to an integer power. A negative exponent gives the
    /// reciprocal power. The exponent need not fit in the decimal type.
    ///
    /// # Errors
    ///
    /// Fixed-point types reject overflow and nonfinite results.
    ///
    /// ```
    /// use numkit::{Exp, d64, dec};
    ///
    /// assert_eq!(Exp::try_powi(&dec!(2 as d64), -3)?, dec!(0.125 as d64));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_powi(&self, exponent: i32) -> Result<Self, ConversionError>;

    functions! {
        /// Compute e raised to `self`. For the change in a quantity growing
        /// at a small continuous rate, use [`Self::try_exp_m1`].
        ///
        /// ```
        /// use numkit::{Exp, Fixed64};
        ///
        /// let rate = Fixed64::<4>::from_raw(500); // 5% continuous growth
        /// assert_eq!(Exp::try_exp(&rate)?.to_string(), "1.0513");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_exp;
        /// Compute two raised to `self`. Fractional inputs represent
        /// fractions of a doubling period.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// assert_eq!(Exp::try_exp2(&dec!(10 as d64))?, dec!(1024 as d64));
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_exp2;
        /// Compute `exp(self) - 1` without rounding the exponential to the
        /// destination first. For a small input, that rounding could erase
        /// the entire change.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// let x = dec!(1e-20 as d64);
        /// assert_eq!(x.exp() - d64::ONE, d64::ZERO);
        /// assert_eq!(Exp::try_exp_m1(&x)?, x);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_exp_m1;
        /// Return the natural logarithm of a positive value. On IEEE
        /// formats either sign of zero gives negative infinity and a
        /// negative finite argument gives NaN.
        ///
        /// ```
        /// use numkit::{Exp, d64};
        ///
        /// assert_eq!(Exp::try_ln(&d64::ONE)?, d64::ZERO);
        /// assert_eq!(Exp::try_ln(&d64::ZERO)?, d64::NEG_INFINITY);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_ln;
        /// Compute the natural logarithm of `1 + self` for `self > -1`.
        /// This retains small changes even when adding them to one would
        /// round the sum back to one.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// let x = dec!(1e-20 as d64);
        /// assert_eq!(d64::ONE + x, d64::ONE);
        /// assert_eq!(Exp::try_ln_1p(&x)?, x);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_ln_1p;
        /// Return the base-two logarithm of a positive value, the number
        /// of doublings needed to reach it from one.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// assert_eq!(Exp::try_log2(&dec!(0.125 as d64))?, dec!(-3 as d64));
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_log2;
        /// Return the exponent to which `base` must be raised to obtain
        /// `self`. Both arguments must be positive and `base` must differ
        /// from one. Bases between zero and one are allowed.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// let base = dec!(0.5 as d64);
        /// assert_eq!(Exp::try_log(&dec!(8 as d64), &base)?, dec!(-3 as d64));
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_log(base);
        /// Return the base-ten logarithm of a positive value. For an
        /// exact power of ten this is the exponent of its leading digit.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// assert_eq!(Exp::try_log10(&dec!(0.001 as d64))?, dec!(-3 as d64));
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_log10;
        /// Raise `self` to a real exponent. A negative finite base
        /// requires an integral exponent for a real result here. Use
        /// [`Roots::try_cbrt`] for a real cube root of a negative number.
        ///
        /// ```
        /// use numkit::{Exp, d64, dec};
        ///
        /// let x = dec!(16 as d64);
        /// assert_eq!(Exp::try_pow(&x, &dec!(0.25 as d64))?, dec!(2 as d64));
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_pow(exponent);
    }
}

/// Trigonometric functions in radians, except for [`Self::try_sin_pi`]
/// and [`Self::try_cos_pi`], which take half-turns. An IEEE format
/// returns [`ConversionError::Range`] if argument reduction or rounding
/// needs more precision than is available.
pub trait Trig: Sized {
    /// Return the ratio of a circle's circumference to its diameter,
    /// rounded to the destination. Use [`Self::try_sin_pi`] or
    /// [`Self::try_cos_pi`] for angles given in multiples of π.
    ///
    /// # Errors
    ///
    /// A fixed-point scale may leave too few integer digits to hold pi.
    ///
    /// ```
    /// use numkit::{Trig, Fixed64};
    ///
    /// let pi: Fixed64<4> = Trig::try_pi()?;
    /// assert_eq!(pi.to_string(), "3.1416");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_pi() -> Result<Self, ConversionError>;

    /// Return `(sin(self), cos(self))` for an angle in radians.
    /// The bounded implementations share the argument reduction.
    ///
    /// # Errors
    ///
    /// Returns the first error if either result cannot fit.
    ///
    /// ```
    /// use numkit::{Trig, d64};
    ///
    /// let (sin, cos) = Trig::try_sin_cos(&d64::ZERO)?;
    /// assert_eq!((sin, cos), (d64::ZERO, d64::ONE));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn try_sin_cos(&self) -> Result<(Self, Self), ConversionError> {
        Ok((self.try_sin()?, self.try_cos()?))
    }

    functions! {
        /// Return the sine of an angle in radians. For angles already
        /// expressed in half-turns, use [`Self::try_sin_pi`].
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let angle = dec!(1 as Fixed64<4>);
        /// assert_eq!(Trig::try_sin(&angle)?.to_string(), "0.8415");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_sin;
        /// Return the cosine of an angle in radians. Use [`Self::try_sin_cos`]
        /// when both coordinates of a point on the unit circle are needed.
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let angle = dec!(1 as Fixed64<4>);
        /// assert_eq!(Trig::try_cos(&angle)?.to_string(), "0.5403");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_cos;
        /// Return the sine of π times `self`. Reducing the number of
        /// half-turns before multiplying by π preserves exact zeros
        /// at integer arguments.
        ///
        /// ```
        /// use numkit::{Trig, d64, dec};
        ///
        /// assert_eq!(Trig::try_sin_pi(&dec!(0.5 as d64))?, d64::ONE);
        /// assert_eq!(Trig::try_sin_pi(&d64::ONE)?, d64::ZERO);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_sin_pi;
        /// Return the cosine of π times `self`. Reducing the number of
        /// half-turns first avoids rounding π at the destination precision.
        ///
        /// ```
        /// use numkit::{Trig, d64, dec};
        ///
        /// assert_eq!(Trig::try_cos_pi(&dec!(0.5 as d64))?, d64::ZERO);
        /// assert_eq!(Trig::try_cos_pi(&d64::ONE)?, -d64::ONE);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_cos_pi;
        /// Return the tangent of an angle in radians. The magnitude grows
        /// without bound near odd multiples of π/2.
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let angle = dec!(1 as Fixed64<4>);
        /// assert_eq!(Trig::try_tan(&angle)?.to_string(), "1.5574");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_tan;
        /// Return the principal inverse sine in radians, between −π/2
        /// and π/2. The real domain is `[-1, 1]`.
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let x = dec!(0.5 as Fixed64<4>);
        /// assert_eq!(Trig::try_asin(&x)?.to_string(), "0.5236");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_asin;
        /// Return the principal inverse cosine in radians, between zero
        /// and π. The real domain is `[-1, 1]`.
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let x = dec!(0.5 as Fixed64<4>);
        /// assert_eq!(Trig::try_acos(&x)?.to_string(), "1.0472");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_acos;
        /// Return the inverse tangent of a slope in radians. Finite inputs
        /// give angles between −π/2 and π/2. For a point with a known
        /// quadrant use [`Self::try_atan2`].
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let slope = dec!(1 as Fixed64<4>);
        /// assert_eq!(Trig::try_atan(&slope)?.to_string(), "0.7854");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_atan;
        /// Return the polar angle of `(x, self)` in radians from −π to π.
        /// The receiver is the y coordinate. Using both signs distinguishes
        /// opposite quadrants with the same slope.
        ///
        /// ```
        /// use numkit::{Trig, Fixed64, dec};
        ///
        /// let y = dec!(1 as Fixed64<4>);
        /// let x = dec!(-1 as Fixed64<4>);
        /// assert_eq!(Trig::try_atan2(&y, &x)?.to_string(), "2.3562");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_atan2(x);
    }
}

/// Special functions computed with guard digits. Correct rounding is not guaranteed.
pub trait Special: Sized {
    functions! {
        /// Return the Gaussian error function, the integral of
        /// `2 exp(-t²) / √π` from zero to `self`. For a small positive
        /// tail, use [`Self::try_erfc`].
        ///
        /// ```
        /// use numkit::{Special, Fixed64, dec};
        ///
        /// let x = dec!(1 as Fixed64<4>);
        /// assert_eq!(Special::try_erf(&x)?.to_string(), "0.8427");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_erf;
        /// Return the complementary error function `1 - erf(self)`.
        /// Evaluating the tail directly preserves small values even
        /// when the rounded error function is already one.
        ///
        /// ```
        /// use numkit::{Special, d64, dec};
        ///
        /// let x = dec!(8 as d64);
        /// assert_eq!(Special::try_erf(&x)?, d64::ONE);
        /// assert!(Special::try_erfc(&x)? > d64::ZERO);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_erfc;
        /// Return the real gamma function. For a positive integer `n`,
        /// `Γ(n) = (n - 1)!`. Negative integer arguments are poles.
        ///
        /// ```
        /// use numkit::{Special, d64, dec};
        ///
        /// assert_eq!(Special::try_gamma(&dec!(6 as d64))?, dec!(120 as d64));
        /// assert!(Special::try_gamma(&-d64::ONE)?.is_nan());
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_gamma;
    }
}

/// Hyperbolic functions and their real inverses. An IEEE format returns
/// [`ConversionError::Range`] if the available precision cannot settle
/// the rounding.
pub trait Hyperbolic: Sized {
    functions! {
        /// Return the hyperbolic sine, `(exp(x) - exp(-x)) / 2`.
        /// The result has the sign of the argument.
        ///
        /// ```
        /// use numkit::{Hyperbolic, Fixed64, dec};
        ///
        /// let x = dec!(-1 as Fixed64<4>);
        /// assert_eq!(Hyperbolic::try_sinh(&x)?.to_string(), "-1.1752");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_sinh;
        /// Return the hyperbolic cosine, `(exp(x) + exp(-x)) / 2`.
        /// For real arguments the result is at least one.
        ///
        /// ```
        /// use numkit::{Hyperbolic, Fixed64, dec};
        ///
        /// let x = dec!(-1 as Fixed64<4>);
        /// assert_eq!(Hyperbolic::try_cosh(&x)?.to_string(), "1.5431");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_cosh;
        /// Return the hyperbolic tangent, `sinh(x) / cosh(x)`.
        /// The result approaches ±1 as the magnitude of the input grows.
        ///
        /// ```
        /// use numkit::{Hyperbolic, Fixed64, dec};
        ///
        /// let x = dec!(1 as Fixed64<4>);
        /// assert_eq!(Hyperbolic::try_tanh(&x)?.to_string(), "0.7616");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_tanh;
        /// Return the real number whose hyperbolic sine is `self`.
        /// The inverse is defined for every finite input.
        ///
        /// ```
        /// use numkit::{Hyperbolic, Fixed64, dec};
        ///
        /// let x = dec!(-1 as Fixed64<4>);
        /// assert_eq!(Hyperbolic::try_asinh(&x)?.to_string(), "-0.8814");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_asinh;
        /// Return the nonnegative number whose hyperbolic cosine is
        /// `self`. The real domain starts at one.
        ///
        /// ```
        /// use numkit::{Hyperbolic, Fixed64, dec};
        ///
        /// let x = dec!(2 as Fixed64<4>);
        /// assert_eq!(Hyperbolic::try_acosh(&x)?.to_string(), "1.3170");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_acosh;
        /// Return the number whose hyperbolic tangent is `self`.
        /// A finite real result requires `-1 < self < 1`.
        ///
        /// ```
        /// use numkit::{Hyperbolic, Fixed64, dec};
        ///
        /// let x = dec!(0.5 as Fixed64<4>);
        /// assert_eq!(Hyperbolic::try_atanh(&x)?.to_string(), "0.5493");
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_atanh;
    }
}

/// Decode a wide signed coefficient for allocation-free cross-format conversions.
pub(crate) fn extended(x: &impl Operand) -> Option<Value> {
    let (words, scale) = x.extended()?;
    let mut v = Fixed256::<0>::from_raw(words).fields();
    v.e = -i64::from(scale);
    Some(v)
}

/// Only i32 scales and decimal256 can exceed the ordinary reduction
/// table. Their alloc builds keep the full adaptive runtime reducer.
macro_rules! radians {
    (Scaled96, $emit:ident $($args:tt)*) => {radians!(@large $emit $($args)*);};
    (Scaled128, $emit:ident $($args:tt)*) => {radians!(@large $emit $($args)*);};
    (Scaled256, $emit:ident $($args:tt)*) => {radians!(@large $emit $($args)*);};
    (Bid256, $emit:ident $($args:tt)*) => {radians!(@large $emit $($args)*);};
    (Dpd256, $emit:ident $($args:tt)*) => {radians!(@large $emit $($args)*);};
    (@large $emit:ident $($args:tt)*) => {
        #[cfg(feature="alloc")]
        $emit!([] extended_trig,extended_sin_cos $($args)*);
        #[cfg(not(feature="alloc"))]
        $emit!([const] trig,sin_cos $($args)*);
    };
    ($t:ident, $emit:ident $($args:tt)*) => {
        $emit!([const] trig,sin_cos $($args)*);
    };
}
pub(crate) use radians;
const _: () = assert!(32768 + 210 <= elementary::constants::TURNS.len());

/// Resolve the backend and operand count at compile time. In particular,
/// unary calls never construct or decode a placeholder second operand.
macro_rules! math {
    (@trig bounded, $t:ident, sin, $x:ident) => { $x.try_sin() };
    (@trig bounded, $t:ident, cos, $x:ident) => { $x.try_cos() };
    (@trig bounded, $t:ident, tan, $x:ident) => { $x.try_tan() };
    (@trig bounded, $t:ident, sin_cos, $x:ident) => { $x.try_sin_cos() };
    (@trig $backend:ident, $t:ident, $op:ident, $x:ident) => {
        math!($backend, $op, $x)
    };
    (context, powi, $x:ident, $n:ident) => {
        Ok(Context::default().powi($x, $n))
    };
    (bounded, powi, $x:ident, $n:ident) => {{
        let x = elementary::Input::from($x.fields());
        let n = Decoded::finite($n < 0, u128::from($n.unsigned_abs()), 0).into();
        if let Some(z) = elementary::small_power(&x, &n, Self::POWER_DIGITS) {
            return Self::finish_math(elementary::Output::Finite(z), Rounding::HalfEven);
        }
        if let Some(z) = Self::quick(elementary::plan::pow(&x, &n), Rounding::HalfEven) {
            return Ok(z);
        }
        if Self::power_exceeds(&x, &n) {
            return Err(ConversionError::Range);
        }
        Self::finish_math(elementary::pow(x, n), Rounding::HalfEven)
    }};
    (bounded, pi) => { Self::try_pi() };
    (bounded, e) => { Self::try_e() };
    (bounded, cbrt, $x:ident) => { $x.try_cbrt() };
    (bounded, hypot, $x:ident, $y:ident) => { $x.try_hypot($y) };
    (bounded, hypot3, $x:ident, $y:ident, $z:ident) => { $x.try_hypot3($y,$z) };
    (ieee_root, $x:ident) => { Ok($x.sqrt()) };
    (binary_root, $x:ident) => { math!(binary, sqrt, $x) };
    (binary, $op:ident $(, $arg:ident)*) => {{
        let mut ctx = crate::binary::Context::DEFAULT;
        let value = ctx.$op($($arg),*);
        if ctx.status().contains(crate::Status::INSUFFICIENT_STORAGE) {
            Err(ConversionError::Range)
        } else {
            Ok(value)
        }
    }};
    (context_root, $x:ident) => { math!(context, sqrt, $x) };
    (fixed_root, $x:ident) => { crate::DecimalFixed::try_sqrt_round($x, Rounding::HalfEven) };
    (context, $op:ident $(, $arg:ident)*) => {{
        let mut ctx = Context::DEFAULT;
        Ok(ctx.$op($($arg),*))
    }};
    (ieee, sin_cos, $x:ident) => {{
        let ((s, sf), (c, cf)) = $x.sin_cos_round(Rounding::HalfEven);
        if (sf | cf).contains(crate::Status::INSUFFICIENT_STORAGE) {
            Err(ConversionError::Range)
        } else {
            Ok((s, c))
        }
    }};
    (ieee, exp, $x:ident) => { math!(@rounded $x, exp_round) };
    (ieee, exp2, $x:ident) => { math!(@rounded $x, exp2_round) };
    (ieee, exp_m1, $x:ident) => { math!(@rounded $x, exp_m1_round) };
    (ieee, ln, $x:ident) => { math!(@rounded $x, ln_round) };
    (ieee, ln_1p, $x:ident) => { math!(@rounded $x, ln_1p_round) };
    (ieee, log2, $x:ident) => { math!(@rounded $x, log2_round) };
    (ieee, log10, $x:ident) => { math!(@rounded $x, log10_round) };
    (ieee, sin, $x:ident) => { math!(@rounded $x, sin_round) };
    (ieee, cos, $x:ident) => { math!(@rounded $x, cos_round) };
    (ieee, tan, $x:ident) => { math!(@rounded $x, tan_round) };
    (ieee, sin_pi, $x:ident) => { math!(@rounded $x, sin_pi_round) };
    (ieee, cos_pi, $x:ident) => { math!(@rounded $x, cos_pi_round) };
    (ieee, asin, $x:ident) => { math!(@rounded $x, asin_round) };
    (ieee, acos, $x:ident) => { math!(@rounded $x, acos_round) };
    (ieee, atan, $x:ident) => { math!(@rounded $x, atan_round) };
    (ieee, sinh, $x:ident) => { math!(@rounded $x, sinh_round) };
    (ieee, cosh, $x:ident) => { math!(@rounded $x, cosh_round) };
    (ieee, tanh, $x:ident) => { math!(@rounded $x, tanh_round) };
    (ieee, asinh, $x:ident) => { math!(@rounded $x, asinh_round) };
    (ieee, acosh, $x:ident) => { math!(@rounded $x, acosh_round) };
    (ieee, atanh, $x:ident) => { math!(@rounded $x, atanh_round) };
    (ieee, atan2, $y:ident, $x:ident) => { math!(@rounded $y, atan2_round, $x) };
    (@rounded $x:ident, $op:ident $(, $other:ident)?) => {{
        let (value, flags) = $x.$op($(*$other,)? Rounding::HalfEven);
        if flags.contains(crate::Status::INSUFFICIENT_STORAGE) {
            Err(ConversionError::Range)
        } else {
            Ok(value)
        }
    }};
    (ieee, $op:ident $(, $arg:ident)*) => {
        math!(bounded, $op $(, $arg)*)
    };
    // These have no fast kernel.
    (bounded, erf, $x:ident) => { math!(@wide erf, $x) };
    (bounded, erfc, $x:ident) => { math!(@wide erfc, $x) };
    (bounded, gamma, $x:ident) => { math!(@wide gamma, $x) };
    (@wide $op:ident, $x:ident) => {
        Self::finish_math(elementary::$op($x.fields().into()), Rounding::HalfEven)
    };
    (bounded, $op:ident, $x:ident) => {{
        let x = elementary::Input::from($x.fields());
        math!(@planned $op, x)
    }};
    (bounded, $op:ident, $x:ident, $y:ident) => {{
        let x = elementary::Input::from($x.fields());
        let y = elementary::Input::from($y.fields());
        math!(@planned $op, x, y)
    }};
    // Fall back to the wide workspace when the fast result is uncertain.
    (@planned $op:ident $(, $arg:ident)+) => {{
        if let Some(z) = Self::quick(elementary::plan::$op($(&$arg),+), Rounding::HalfEven) {
            return Ok(z);
        }
        Self::finish_math(elementary::$op($($arg),+), Rounding::HalfEven)
    }};
    (@impl $backend:ident, $root:ident, $t:ident $(<$($scale:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $scale: i16),+>)? Roots for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_sqrt(&self) -> Result<Self, ConversionError> {
                math!($root, self)
            }

            fn try_hypot3(&self, y: &Self, z: &Self) -> Result<Self, ConversionError> {
                math!($backend, hypot3, self, y, z)
            }

            math!(@methods $backend;
                try_cbrt => cbrt;
                try_hypot => hypot(other);
            );
        }

        impl$(<$(const $scale: i16),+>)? Exp for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_e() -> Result<Self, ConversionError> {
                math!($backend, e)
            }

            fn try_powi(&self, exponent: i32) -> Result<Self, ConversionError> {
                math!($backend, powi, self, exponent)
            }

            math!(@methods $backend;
                try_exp => exp;
                try_exp2 => exp2;
                try_exp_m1 => exp_m1;
                try_ln => ln;
                try_ln_1p => ln_1p;
                try_log2 => log2;
                try_log => log_base(base);
                try_log10 => log10;
                try_pow => pow(exponent);
            );
        }

        impl$(<$(const $scale: i16),+>)? Trig for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_pi() -> Result<Self, ConversionError> {
                math!($backend, pi)
            }

            fn try_sin(&self) -> Result<Self, ConversionError> {
                math!(@trig $backend, $t, sin, self)
            }

            fn try_cos(&self) -> Result<Self, ConversionError> {
                math!(@trig $backend, $t, cos, self)
            }

            fn try_tan(&self) -> Result<Self, ConversionError> {
                math!(@trig $backend, $t, tan, self)
            }

            fn try_sin_cos(&self) -> Result<(Self, Self), ConversionError> {
                math!(@trig $backend, $t, sin_cos, self)
            }

            math!(@methods $backend;
                try_sin_pi => sin_pi;
                try_cos_pi => cos_pi;
                try_asin => asin;
                try_acos => acos;
                try_atan => atan;
                try_atan2 => atan2(x);
            );
        }

        impl$(<$(const $scale: i16),+>)? Special for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            math!(@methods $backend;
                try_erf => erf;
                try_erfc => erfc;
                try_gamma => gamma;
            );
        }

        impl$(<$(const $scale: i16),+>)? Hyperbolic for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            math!(@methods $backend;
                try_sinh => sinh;
                try_cosh => cosh;
                try_tanh => tanh;
                try_asinh => asinh;
                try_acosh => acosh;
                try_atanh => atanh;
            );
        }
    };
    (@methods $backend:ident; $($method:ident => $op:ident $(($rhs:ident))?;)*) => {
        $(
            fn $method(&self, $($rhs: &Self,)?) -> Result<Self, ConversionError> {
                math!($backend, $op, self $(, $rhs)?)
            }
        )*
    };
}

/// Floating operators already select the correct format and rounding.
macro_rules! floating {
    ($t:ident) => {
        math!(@impl ieee, ieee_root, $t);

        impl Convert for $t {
            fn to_f32(&self) -> crate::Conversion<f32> {
                Self::to_f32(self)
            }

            fn to_f64(&self) -> crate::Conversion<f64> {
                Self::to_f64(self)
            }

            fn try_from_exact(x: &impl Operand) -> Result<Self, ConversionError> {
                if let Some(v) = x.bounded() {
                    return Self::exact(v);
                }
                if let Some(v)=x.wide_word(){return Self::exact_wide(v)}
                if let Some(v) = extended(x) {
                    return Self::exact_finite(v);
                }
                #[cfg(feature = "alloc")]
                {
                    Self::try_from(x.try_as_decimal()?.as_ref())
                }
                #[cfg(not(feature = "alloc"))]
                {
                    Err(ConversionError::Range)
                }
            }

            fn try_from_rounded(x: &impl Operand, mode: Rounding) -> Result<Self, ConversionError> {
                Self::try_from_with_status(x, mode).map(|(z, _)| z)
            }
        }

        impl Arithmetic for $t {
            fn try_mul_add(&self, b: &Self, c: &Self) -> Result<Self, ConversionError> {
                Ok(self.mul_add(*b, *c))
            }

            fn try_neg(&self) -> Result<Self, ConversionError> {
                Ok(-self)
            }

            fn try_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self + rhs)
            }

            fn try_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self - rhs)
            }

            fn try_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self * rhs)
            }

            fn try_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self / rhs)
            }

            fn try_rem(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self % rhs)
            }
        }
    };
}

/// Interchange operands share the generic API with fixed point, but
/// regular arithmetic, fused products and roots use their own word format.
macro_rules! interchange {
    ($t:ident $(,$wide:ident)?) => {
        impl SealedOperand for $t {}

        impl Operand for $t {
            fn bounded(&self) -> Option<Decoded> {
                interchange!(@inline self $(,$wide)?)
            }
            fn wide_word(&self)->Option<crate::interchange::Fields>{
                interchange!(@wide self $(,$wide)?)
            }

            #[cfg(feature = "alloc")]
            fn as_decimal(&self) -> Cow<'_, Decimal> {
                Cow::Owned(self.to_decimal())
            }
        }

        impl $t {
            /// Round a fast approximation if the result is certain.
            #[inline(never)]
            pub(crate) const fn quick(op: Option<elementary::approx::Op>, mode: Rounding) -> Option<Self> {
                Self::quick_round(crate::elementary::kernel::some!(op), mode)
            }

            /// Longest exact power that rounds quickly.
            pub(crate) const POWER_DIGITS: u64 = if $t::DIGITS <= 16 {
                77
            } else {
                $t::DIGITS as u64 + 77
            };

            /// Overflow is a result, not an error.
            pub(crate) const fn power_exceeds(_: &elementary::Input, _: &elementary::Input) -> bool {
                false
            }

            /// Round a bounded result or preserve the diagnostic payload.
            pub(crate) const fn finish_math(z: Output, mode:Rounding) -> Result<Self, ConversionError> {
                match z {
                    Output::Range => Err(ConversionError::Range),
                    Output::Finite(v) if matches!(mode,Rounding::HalfEven) => Ok(Self::rounded(v)),
                    Output::Finite(v) => Ok(Self::reduction_round(v,mode).0),
                    Output::Special(s) => Self::exact_wide(s),
                }
            }
        }

        floating!($t);
    };
    (@inline $x:ident)=>{Some($x.fields())};
    (@inline $x:ident,wide)=>{None};
    (@wide $x:ident)=>{None};
    (@wide $x:ident,wide)=>{Some($x.fields())};
}

#[cfg(feature = "alloc")]
math!(@impl context, context_root, Decimal);
#[cfg(feature = "alloc")]
math!(@impl binary, binary_root, Float);

#[cfg(feature = "alloc")]
impl Convert for Decimal {
    fn to_f32(&self) -> crate::Conversion<f32> {
        Self::to_f32(self)
    }

    fn to_f64(&self) -> crate::Conversion<f64> {
        Self::to_f64(self)
    }

    fn try_from_exact(x: &impl Operand) -> Result<Self, ConversionError> {
        Ok(x.try_as_decimal()?.into_owned())
    }

    fn try_from_rounded(x: &impl Operand, _: Rounding) -> Result<Self, ConversionError> {
        Self::try_from_exact(x)
    }
}

#[cfg(feature = "alloc")]
impl SealedOperand for Float {}

#[cfg(feature = "alloc")]
impl Operand for Float {
    fn as_decimal(&self) -> Cow<'_, Decimal> {
        self.try_as_decimal().unwrap_or(Cow::Owned(Decimal::SNAN))
    }

    fn try_as_decimal(&self) -> Result<Cow<'_, Decimal>, ConversionError> {
        self.to_decimal_exact().map(Cow::Owned)
    }

    fn as_binary(&self) -> Option<&Float> {
        Some(self)
    }
}

#[cfg(feature = "alloc")]
impl Convert for Float {
    fn to_f32(&self) -> crate::Conversion<f32> {
        self.to_f32()
    }
    fn to_f64(&self) -> crate::Conversion<f64> {
        self.to_f64()
    }

    fn try_from_exact(x: &impl Operand) -> Result<Self, ConversionError> {
        if let Some(f) = x.as_binary() {
            return Ok(f.clone());
        }
        let d = x.try_as_decimal()?;
        if d.is_nan() && d.coeff != crate::Small(0) {
            return Err(ConversionError::Inexact);
        }
        Self::try_from(d.as_ref())
    }

    fn try_from_rounded(x: &impl Operand, mode: Rounding) -> Result<Self, ConversionError> {
        let mut cx = crate::binary::Context::DEFAULT.with_rounding(mode);
        if let Some(f) = x.as_binary() {
            return Ok(cx.round(f));
        }
        let z = cx.from_decimal(x.try_as_decimal()?.as_ref());
        if cx.status().contains(crate::Status::INSUFFICIENT_STORAGE) {
            return Err(ConversionError::Range);
        }
        Ok(z)
    }
}

/// Both heap-backed floats use exact products and sums by default.
#[cfg(feature = "alloc")]
macro_rules! arbitrary_arithmetic {
    ($ty:ident, $cx:path) => {
        impl Arithmetic for $ty {
            fn try_mul_add(&self, b: &Self, c: &Self) -> Result<Self, ConversionError> {
                let mut ctx = <$cx>::UNLIMITED;
                Ok(ctx.fma(self, b, c))
            }

            fn try_neg(&self) -> Result<Self, ConversionError> {
                Ok(-self)
            }

            fn try_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self + rhs)
            }

            fn try_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self - rhs)
            }

            fn try_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self * rhs)
            }

            fn try_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self / rhs)
            }

            fn try_rem(&self, rhs: &Self) -> Result<Self, ConversionError> {
                Ok(self % rhs)
            }
        }
    };
}
#[cfg(feature = "alloc")]
arbitrary_arithmetic!(Decimal, Context);
#[cfg(feature = "alloc")]
arbitrary_arithmetic!(Float, crate::binary::Context);

interchange!(Bid32);
interchange!(Bid64);
interchange!(Bid96);
interchange!(Bid128);
interchange!(Bid256, wide);
interchange!(Dpd256, wide);
interchange!(Dpd32);
interchange!(Dpd64);
interchange!(Dpd96);
interchange!(Dpd128);

impl<const S: i16> SealedOperand for Fixed256<S> {
    fn __numkit_batch_fixed_scale(_: BatchFormat) -> Option<i16> {
        Some(S)
    }
}
impl SealedOperand for Scaled256 {}
impl Operand for Scaled256 {
    fn extended(&self) -> Option<([u64; 4], i32)> {
        Some((self.raw(), self.scale()))
    }
    #[cfg(feature = "alloc")]
    fn as_decimal(&self) -> Cow<'_, Decimal> {
        Cow::Owned((*self).into())
    }
}

impl<const P: i16, const S: i16> SealedOperand for Numeric<P, S>
where
    (): crate::NumericPrecision<P>,
{
    fn __numkit_batch_fixed_scale(_: BatchFormat) -> Option<i16> {
        Some(S)
    }
}
impl<const P: i16, const S: i16> Operand for Numeric<P, S>
where
    (): crate::NumericPrecision<P>,
{
    fn extended(&self) -> Option<([u64; 4], i32)> {
        Some((self.raw(), i32::from(S)))
    }

    #[cfg(feature = "alloc")]
    fn as_decimal(&self) -> Cow<'_, Decimal> {
        Cow::Owned((*self).into())
    }
}

impl<const S: i16> SealedOperand for UFixed256<S> {}

impl<const S: i16> Operand for UFixed256<S> {
    fn wide_word(&self) -> Option<crate::interchange::Fields> {
        // The top bit is an unsigned magnitude, not a two's-complement sign.
        Some(self.fields())
    }

    #[cfg(feature = "alloc")]
    fn as_decimal(&self) -> Cow<'_, Decimal> {
        Cow::Owned((*self).into())
    }
}

impl<const S: i16> Operand for Fixed256<S> {
    fn extended(&self) -> Option<([u64; 4], i32)> {
        Some((self.raw(), i32::from(S)))
    }

    #[cfg(feature = "alloc")]
    fn as_decimal(&self) -> Cow<'_, Decimal> {
        Cow::Owned((*self).into())
    }
}

/// Keep checked arithmetic on the native coefficient paths. In particular,
/// a fixed product must be rounded directly to the requested scale.
macro_rules! fixed {
    ($t:ident $(<$($scale:ident),+>)? $(where $prec:ident)?, $neg:expr $(, $round:expr)?) => {
        fixed!(@convert $t$(<$($scale),+>)? $(where $prec)?);
        fixed!(@math $t$(<$($scale),+>)? $(where $prec)?);
        fixed!(@arithmetic $t$(<$($scale),+>)? $(where $prec)?, $neg $(, $round)?);
    };
    (@constant) => { false };
    (@constant <$($scale:ident),+>) => { true };
    (@operand Fixed256<S>) => {};
    (@operand UFixed256<S>) => {};
    (@operand Numeric<P,S>) => {};
    (@operand Scaled256) => {};
    (@operand $t:ident $(<$scale:ident>)?) => {
        impl$(<const $scale: i16>)? SealedOperand for $t$(<$scale>)? {
            $(
                fn __numkit_batch_fixed_scale(_: BatchFormat) -> Option<i16> {
                    Some($scale)
                }
            )?
        }

        impl$(<const $scale: i16>)? Operand for $t$(<$scale>)? {
            fn bounded(&self) -> Option<Decoded> {
                Some(self.fields())
            }

            #[cfg(feature = "alloc")]
            fn as_decimal(&self) -> Cow<'_, Decimal> {
                Cow::Owned((*self).into())
            }
        }

    };
    (@math $t:ident $(<$($scale:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $scale: i16),+>)? $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Fit both ends of a fast approximation. A runtime scale also
            /// depends on whether the result is exact. Truncation separates
            /// the ends of an interval around a representable value.
            #[inline(never)]
            pub(crate) const fn quick(op: Option<elementary::approx::Op>, mode: Rounding) -> Option<Self> {
                let op = crate::elementary::kernel::some!(op);
                let (lo, hi) = crate::elementary::kernel::some!(match size_of::<Self>() {
                    ..=8 => crate::elementary::kernel::some!(op.eval::<2>()).interval(),
                    9..=20 => crate::elementary::kernel::some!(op.eval::<3>()).interval(),
                    _ => crate::elementary::kernel::some!(op.eval::<5>()).interval(),
                });
                Self::within(lo, hi, mode)
            }

            /// Like [`Self::quick`] for the sine and cosine after one
            /// reduction.
            #[inline(never)]
            pub(crate) const fn quick_pair(x: Option<elementary::approx::Arg>, mode: Rounding) -> Option<(Self, Self)> {
                let x = crate::elementary::kernel::some!(x);
                let ((a, b), (c, d)) = crate::elementary::kernel::some!(match size_of::<Self>() {
                    ..=8 => elementary::approx::angle_intervals::<2>(x),
                    9..=20 => elementary::approx::angle_intervals::<3>(x),
                    _ => elementary::approx::angle_intervals::<5>(x),
                });
                Some((
                    crate::elementary::kernel::some!(Self::within(a, b, mode)),
                    crate::elementary::kernel::some!(Self::within(c, d, mode)),
                ))
            }

            /// Round an interval if every value in it has the same result.
            const fn within(
                lo: crate::bounded::Value,
                hi: crate::bounded::Value,
                mode: Rounding,
            ) -> Option<Self> {
                if !fixed!(@constant $(<$($scale),+>)?) {
                    crate::elementary::kernel::some!(Self::same(lo, hi, Rounding::Down));
                }
                Self::same(lo, hi, mode)
            }

            /// Longest exact power that rounds quickly.
            pub(crate) const POWER_DIGITS: u64 = match size_of::<Self>() {
                ..=12 => 77,
                13..=24 => 116,
                _ => 153,
            };

            /// Whether an integer power is certainly out of range.
            pub(crate) const fn power_exceeds(x: &elementary::Input, y: &elementary::Input) -> bool {
                let top = const { Self::MAX.fields().elementary().top() };
                elementary::power_exceeds(x, y, top)
            }

            /// Common rounded value of both ends of an interval.
            const fn same(
                lo: crate::bounded::Value,
                hi: crate::bounded::Value,
                mode: Rounding,
            ) -> Option<Self> {
                let (Ok(a), Ok(b)) = (Self::fit(lo, Some(mode)), Self::fit(hi, Some(mode))) else {
                    return None;
                };
                if a.fields().elementary().same(&b.fields().elementary()) {
                    return Some(a);
                }
                None
            }

            /// Apply the destination scale once and reject special values.
            pub(crate) const fn finish_math(z: Output, mode:Rounding) -> Result<Self, ConversionError> {
                match z {
                    Output::Range => Err(ConversionError::Range),
                    Output::Finite(v) => Self::fit(v, Some(mode)),
                    Output::Special(_) => Err(ConversionError::NonFinite),
                }
            }
        }

        math!(@impl bounded, fixed_root, $t$(<$($scale),+>)? $(where $prec)?);
    };
    (@convert $t:ident $(<$($scale:ident),+>)? $(where $prec:ident)?) => {
        fixed!(@operand $t$(<$($scale),+>)?);

        impl$(<$(const $scale: i16),+>)? Convert for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn to_f32(&self) -> crate::Conversion<f32> {
                Self::to_f32(self)
            }

            fn to_f64(&self) -> crate::Conversion<f64> {
                Self::to_f64(self)
            }

            fn try_from_exact(x: &impl Operand) -> Result<Self, ConversionError> {
                Self::from_operand(x, None)
            }

            fn try_from_rounded(x: &impl Operand, mode: Rounding) -> Result<Self, ConversionError> {
                Self::from_operand(x, Some(mode))
            }
        }

        impl$(<$(const $scale: i16),+>)? $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Keep the original coefficient until the destination has chosen
            /// a scale. In particular, a Fixed256 input may need all four limbs.
            fn from_operand(x: &impl Operand, mode: Option<Rounding>) -> Result<Self, ConversionError> {
                if let Some(v) = x.bounded() {
                    if v.kind != Kind::Finite {
                        return Err(ConversionError::NonFinite);
                    }
                    return Self::fit(v.wide(), mode);
                }
                if let Some(v)=x.wide_word(){
                    if v.kind!=Kind::Finite{return Err(ConversionError::NonFinite)}
                    return Self::fit(v.wide(),mode)
                }
                if let Some(v) = extended(x) {
                    return Self::fit(v, mode);
                }
                #[cfg(feature = "alloc")]
                {
                    let value = x.try_as_decimal()?;
                    match mode {
                        Some(r) => Self::round_from(value.as_ref(), r),
                        None => Self::try_from(value.as_ref()),
                    }
                }
                #[cfg(not(feature = "alloc"))]
                {
                    Err(ConversionError::Range)
                }
            }
        }
    };
    (@arithmetic $t:ident $(<$($scale:ident),+>)? $(where $prec:ident)?, $neg:expr $(, $round:expr)?) => {
        impl$(<$(const $scale: i16),+>)? Arithmetic for $t$(<$($scale),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_mul_add(&self, b: &Self, c: &Self) -> Result<Self, ConversionError> {
                crate::DecimalFixed::try_mul_add_round(self, b, c, Rounding::HalfEven)
            }

            fn try_neg(&self) -> Result<Self, ConversionError> {
                ($neg)(*self)
            }

            fn try_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
                self.checked_add(*rhs)
            }

            fn try_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
                self.checked_sub(*rhs)
            }

            fn try_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
                self.checked_mul(*rhs $(, $round)?)
            }

            fn try_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
                self.checked_div(*rhs $(, $round)?)
            }

            fn try_rem(&self, rhs: &Self) -> Result<Self, ConversionError> {
                self.checked_rem(*rhs)
            }
        }
    };
}

fixed!(@convert UScaled128);
fixed!(@convert UFixed64<S>);
fixed!(@convert UFixed128<S>);
fixed!(@convert UFixed256<S>);
fixed!(Fixed32<S>, Self::checked_neg, Rounding::HalfEven);
fixed!(Fixed64<S>, Self::checked_neg, Rounding::HalfEven);
fixed!(Fixed96<S>, Self::checked_neg, Rounding::HalfEven);
fixed!(Fixed256<S>, Self::checked_neg, Rounding::HalfEven);
fixed!(Numeric<P,S> where P, Self::checked_neg, Rounding::HalfEven);
fixed!(Fixed128<S>, Self::checked_neg, Rounding::HalfEven);
fixed!(Scaled96, Self::checked_neg, Rounding::HalfEven);
fixed!(Scaled128, Self::checked_neg, Rounding::HalfEven);
fixed!(Compact64, Self::checked_neg, Rounding::HalfEven);
fixed!(Scaled256, Self::checked_neg, Rounding::HalfEven);
fixed!(DotNetDecimal, |v: Self| Ok(-v));
