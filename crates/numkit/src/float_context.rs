//! Context operations shared by arbitrary-precision algorithms.

use core::ops::Range;

#[cfg(feature = "apr")]
use crate::Rational;
#[cfg(feature = "apb")]
use crate::binary;
use crate::{Context, ConversionError, Decimal, Factors, Math, Rounding, Status, Term};

/// Declare and forward the same function signatures for both contexts.
macro_rules! elementary {
    ($emit:ident) => {
        $emit! {
            pi(); e();
            sqrt(x); cbrt(x); hypot(x,y); hypot3(x,y,z);
            exp(x); exp_m1(x); exp2(x); ln(x); ln_1p(x);
            log2(x); log10(x); log_base(x,base); pow(x,y);
            sin(x); cos(x); tan(x); sin_pi(x); cos_pi(x);
            asin(x); acos(x); atan(x); atan2(y,x);
            sinh(x); cosh(x); tanh(x); asinh(x); acosh(x); atanh(x);
            erf(x); erfc(x); gamma(x);
        }
    };
}

/// Elementary functions with zero or more same-type arguments.
macro_rules! declare {
    ($($name:ident($($arg:ident),*);)*) => {$(
        #[doc = concat!("Evaluate [`Context::", stringify!($name), "`] in the selected radix.")]
        fn $name(&mut self, $($arg: &Self::Value),*) -> Self::Value;
    )*};
}

/// Call the corresponding inherent method.
macro_rules! forward {
    ($($name:ident($($arg:ident),*);)*) => {$(
        fn $name(&mut self, $($arg: &Self::Value),*) -> Self::Value {
            self.$name($($arg),*)
        }
    )*};
}

/// A precision and rounding policy for either arbitrary-precision radix.
/// Used by interval, ball and series algorithms to keep intermediate
/// arithmetic in the chosen representation.
///
/// ```
/// use numkit::{Context, Decimal, FloatContext};
///
/// fn gamma_ratio<C: FloatContext>(cx: &mut C, x: &C::Value) -> C::Value {
///     let next = cx.add(x, &C::ONE);
///     let a = cx.gamma(&next);
///     let b = cx.gamma(x);
///     cx.div(&a, &b)
/// }
///
/// let x = Decimal::from(5);
/// assert_eq!(gamma_ratio(&mut Context::default(), &x), x);
/// # #[cfg(feature = "apb")] {
/// let y = numkit::binary::Float::from(5);
/// assert_eq!(gamma_ratio(&mut numkit::binary::Context::new(160)?, &y), y);
/// # }
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
pub trait FloatContext: Copy {
    /// Value stored at each step.
    type Value: Math;
    /// Additive identity.
    const ZERO: Self::Value;
    /// Multiplicative identity.
    const ONE: Self::Value;
    /// Exact arithmetic up to the resource limits.
    const UNLIMITED: Self;
    /// Create a context with the requested number of significant radix digits.
    ///
    /// # Errors
    ///
    /// Rejects precision outside `1..=MAX_PRECISION`.
    fn new(precision: usize) -> Result<Self, crate::InvalidContext>;
    /// Full exponent range with up to four guard places for ball arithmetic.
    ///
    /// # Errors
    ///
    /// Returns a range error if the requested precision is unsupported.
    fn temporary(&self) -> Result<Self, ConversionError> {
        if self.is_unlimited() {
            Ok(Self::UNLIMITED)
        } else {
            // Respect the implementing radix's capacity. Never use fewer
            // places than the caller requested.
            (0..=4)
                .rev()
                .find_map(|extra| Self::new(self.precision().checked_add(extra)?).ok())
                .ok_or(ConversionError::Range)
        }
    }
    /// Working precision in decimal digits or binary bits.
    fn precision(&self) -> usize;
    /// Inclusive adjusted exponent range for normal results.
    fn exponents(&self) -> (i64, i64);
    /// Whether inexact results are rejected.
    fn is_unlimited(&self) -> bool;
    /// Current rounding mode.
    fn rounding(&self) -> Rounding;
    /// Change the rounding direction.
    #[must_use]
    fn with_rounding(self, mode: Rounding) -> Self;
    /// Conditions raised so far.
    fn status(&self) -> Status;
    /// Clear all conditions.
    fn clear_status(&mut self) -> Status;
    /// Accumulate conditions.
    fn raise(&mut self, flags: Status);
    /// Round to the working precision.
    fn round(&mut self, x: &Self::Value) -> Self::Value;
    /// Convert a rational directly.
    #[cfg(feature = "apr")]
    fn rational(&mut self, x: &Rational) -> Self::Value;
    /// Rounded negation.
    fn minus(&mut self, x: &Self::Value) -> Self::Value;
    /// Round to the requested number of fractional digits in the selected radix.
    fn quantize(&mut self, x: &Self::Value, scale: i64) -> Self::Value;
    /// Rounded sum.
    fn add(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value;
    /// Rounded difference.
    fn sub(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value;
    /// Rounded product.
    fn mul(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value;
    /// Rounded quotient.
    fn div(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value;
    /// Fused multiply-add.
    fn fma(&mut self, x: &Self::Value, y: &Self::Value, z: &Self::Value) -> Self::Value;
    elementary!(declare);
    /// Power with an integral exponent.
    fn powi(&mut self, x: &Self::Value, n: i32) -> Self::Value;
    /// Sine and cosine in radians.
    fn sin_cos(&mut self, x: &Self::Value) -> (Self::Value, Self::Value);
    /// Directed square root.
    fn sqrt_round(&mut self, x: &Self::Value, mode: Rounding) -> Self::Value;
    /// Evaluate a generalized continued fraction by the Wallis recurrence.
    fn wallis(&mut self, terms: impl IntoIterator<Item = Term<Self::Value>>)
    -> Option<Self::Value>;
    /// Evaluate a generalized continued fraction by the modified Lentz method.
    fn lentz(&mut self, terms: impl IntoIterator<Item = Term<Self::Value>>) -> Option<Self::Value>;
    /// Sum a finite factored series by binary splitting.
    fn binary_split(
        &mut self,
        range: Range<u64>,
        terms: impl FnMut(u64) -> Factors<Self::Value>,
    ) -> Self::Value;
    /// Double the prefix until successive sums agree or the term limit is reached.
    fn binary_split_dynamic(
        &mut self,
        limit: u64,
        terms: impl FnMut(u64) -> Factors<Self::Value>,
    ) -> Option<Self::Value>;
    /// Rounded midpoint of two finite values.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable midpoint.
    fn midpoint(&mut self, xs: &[Self::Value; 2]) -> Result<Self::Value, ConversionError>;
}

/// Bind the shared arithmetic to each radix's native kernels.
macro_rules! context {
    ($cx:ty,$value:ty,$convert:ident $(, $extra:item)?) => {
        impl FloatContext for $cx {
            type Value = $value;
            $($extra)?
            const ZERO: Self::Value = <$value>::ZERO;
            const ONE: Self::Value = <$value>::ONE;
            const UNLIMITED: Self = Self::UNLIMITED;
            fn new(precision: usize) -> Result<Self, crate::InvalidContext> {
                Self::new(precision)
            }
            fn precision(&self) -> usize {
                self.precision()
            }
            fn exponents(&self) -> (i64, i64) {
                self.exponents()
            }
            fn is_unlimited(&self) -> bool {
                self.exact
            }
            fn rounding(&self) -> Rounding {
                self.rounding
            }
            fn with_rounding(self, mode: Rounding) -> Self {
                self.with_rounding(mode)
            }
            fn status(&self) -> Status {
                self.status()
            }
            fn clear_status(&mut self) -> Status {
                self.clear_status()
            }
            fn raise(&mut self, flags: Status) {
                self.raise(flags)
            }
            fn round(&mut self, x: &Self::Value) -> Self::Value {
                self.round(x)
            }
            #[cfg(feature = "apr")]
            fn rational(&mut self, x: &Rational) -> Self::Value {
                x.$convert(self)
            }
            fn minus(&mut self, x: &Self::Value) -> Self::Value {
                self.minus(x)
            }
            fn quantize(&mut self, x: &Self::Value, scale: i64) -> Self::Value {
                self.quantize(x, scale)
            }
            fn add(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value {
                self.add(x, y)
            }
            fn sub(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value {
                self.sub(x, y)
            }
            fn mul(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value {
                self.mul(x, y)
            }
            fn div(&mut self, x: &Self::Value, y: &Self::Value) -> Self::Value {
                self.div(x, y)
            }
            fn fma(&mut self, x: &Self::Value, y: &Self::Value, z: &Self::Value) -> Self::Value {
                self.fma(x, y, z)
            }
            elementary!(forward);
            fn powi(&mut self, x: &Self::Value, n: i32) -> Self::Value {
                self.powi(x, n)
            }
            fn sin_cos(&mut self, x: &Self::Value) -> (Self::Value, Self::Value) {
                self.sin_cos(x)
            }
            fn sqrt_round(&mut self, x: &Self::Value, mode: Rounding) -> Self::Value {
                self.sqrt_round(x, mode)
            }
            fn wallis(
                &mut self,
                terms: impl IntoIterator<Item = Term<Self::Value>>,
            ) -> Option<Self::Value> {
                self.wallis(terms)
            }
            fn lentz(
                &mut self,
                terms: impl IntoIterator<Item = Term<Self::Value>>,
            ) -> Option<Self::Value> {
                self.lentz(terms)
            }
            fn binary_split(
                &mut self,
                range: Range<u64>,
                terms: impl FnMut(u64) -> Factors<Self::Value>,
            ) -> Self::Value {
                self.binary_split(range, terms)
            }
            fn binary_split_dynamic(
                &mut self,
                limit: u64,
                terms: impl FnMut(u64) -> Factors<Self::Value>,
            ) -> Option<Self::Value> {
                self.binary_split_dynamic(limit, terms)
            }
            fn midpoint(&mut self, xs: &[Self::Value; 2]) -> Result<Self::Value, ConversionError> {
                let x = self.mean(xs)?;
                Ok(if self.exact { self.round(&x) } else { x })
            }
        }
    };
}
context!(
    Context,
    Decimal,
    to_decimal,
    fn temporary(&self) -> Result<Self, ConversionError> {
        Ok(Context {
            p: if self.exact { self.p } else { self.p + 4 },
            exact: self.exact,
            ..Context::DEFAULT
        })
    }
);
#[cfg(feature = "apb")]
context!(binary::Context, binary::Float, to_binary);
