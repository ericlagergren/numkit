//! In-place order statistics with exact fractional ranks.

use super::{Bins, Rounded};
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, InterchangeContext,
    NumClassify, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
    bounded::{Value, product_256},
    cancel,
    traits::{decompose::formats, integer::extend},
};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal};

mod weighted;
pub use weighted::NumWeightedQuantile;
use weighted::select_weighted;

/// Hyndman–Fan sample quantile convention for probability p and sample size N.
///
/// Ranks here start at one. Clip ranks to the sample endpoints. Types 4–9
/// interpolate linearly between adjacent observations at fractional ranks.
///
/// ```
/// use numkit::{Fixed64, QuantileMethod};
/// type Cents = Fixed64<2>;
/// let mut xs = [400, 100, 200, 300].map(Cents::from_raw);
/// assert_eq!(Cents::quantile_with(&mut xs, 1, 4, QuantileMethod::Type1)?.raw(), 100);
/// assert_eq!(Cents::quantile_with(&mut xs, 1, 4, QuantileMethod::Type2)?.raw(), 150);
/// assert_eq!(Cents::quantile(&mut xs, 1, 4)?.raw(), 175);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum QuantileMethod {
    /// Inverse empirical CDF. Select rank ⌈Np⌉.
    Type1,
    /// As in type 1, averaging ranks Np and Np + 1 at integral Np.
    Type2,
    /// Nearest rank to Np, breaking ties toward the even rank.
    Type3,
    /// Interpolate at Np.
    Type4,
    /// Interpolate at Np + 1/2.
    Type5,
    /// Interpolate at (N + 1)p.
    Type6,
    /// Interpolate at 1 + (N − 1)p.
    #[default]
    Type7,
    /// Interpolate at Np + (p + 1)/3.
    Type8,
    /// Interpolate at Np + p/4 + 3/8.
    Type9,
}

impl QuantileMethod {
    /// Return the zero-based lower index and the exact fraction of the
    /// distance to the next observation. Split Np into k + r/d before
    /// applying any offsets, so only the initial product needs all 128 bits.
    const fn rank(self, len: u64, n: u64, d: u64) -> (u64, u128, u128) {
        let (n, d) = (n as u128, d as u128);
        let product = len as u128 * n;
        let (k, r) = (product / d, product % d);
        let (offset, divisor) = match self {
            Self::Type2 if r == 0 => (1, 2),
            Self::Type1 | Self::Type2 => ((r != 0) as u128, 1),
            Self::Type3 => ((2 * r > d || (2 * r == d && k % 2 == 1)) as u128, 1),
            Self::Type4 => (r, d),
            Self::Type5 => (2 * r + d, 2 * d),
            Self::Type6 => (r + n, d),
            Self::Type7 => (r + d - n, d),
            Self::Type8 => (3 * r + n + d, 3 * d),
            Self::Type9 => (8 * r + 2 * n + 3 * d, 8 * d),
        };
        let j = k + offset / divisor;
        if j == 0 {
            (0, 0, 1)
        } else if j >= len as u128 {
            (len - 1, 0, 1)
        } else {
            (j as u64 - 1, offset % divisor, divisor)
        }
    }
}

/// Hyndman–Fan type 7 quantiles. For a sample of length n, take the
/// zero-based rank (n − 1) × numerator / denominator. Interpolate linearly
/// between adjacent ranks and round only the result. The median uses 1/2.
///
/// Selection partitions the caller's slice in place using
/// [total order](NumClassify::total_cmp), including signed zeros and
/// the exponents of equal values. An integral rank selects the observation
/// directly. Bounded formats keep its representation without raising flags.
/// With `alloc`, `Decimal` uses the default context for rounded calls,
/// including integral ranks, and unlimited precision for exact calls.
///
/// For other quantile conventions use [`NumQuantileMethods`].
///
/// Empty samples, zero denominators, numerators greater than the denominator
/// and nonfinite observations are rejected before mutation. Arithmetic errors
/// can leave the sample reordered.
///
/// ```
/// use numkit::Fixed64;
/// type Cents = Fixed64<2>;
/// let mut prices = [400, 100, 200, 300].map(Cents::from_raw);
/// assert_eq!(Cents::median(&mut prices)?.raw(), 250);
/// assert_eq!(Cents::quantile(&mut prices, 1, 4)?.raw(), 175);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
pub trait NumQuantile: Sized {
    /// Type 7 quantile with ties to even.
    ///
    /// # Errors
    ///
    /// Rejects invalid samples or probabilities and excessive expansion.
    fn try_quantile(
        xs: &mut [Self],
        numerator: u64,
        denominator: u64,
    ) -> Result<Self, ConversionError> {
        Ok(Self::try_quantile_round(xs, numerator, denominator, Rounding::HalfEven)?.0)
    }

    /// Type 7 quantile with explicit rounding and final conditions.
    ///
    /// # Errors
    ///
    /// As for [Self::try_quantile].
    fn try_quantile_round(
        xs: &mut [Self],
        numerator: u64,
        denominator: u64,
        mode: Rounding,
    ) -> Rounded<Self>;

    /// Type 7 quantile requiring an exactly representable answer.
    ///
    /// # Errors
    ///
    /// As for [Self::try_quantile]. Also rejects inexact results.
    fn try_quantile_exact(
        xs: &mut [Self],
        numerator: u64,
        denominator: u64,
    ) -> Result<Self, ConversionError>;

    /// Middle observation or mean of the middle pair, with ties to even.
    ///
    /// # Errors
    ///
    /// As for [Self::try_quantile].
    fn try_median(xs: &mut [Self]) -> Result<Self, ConversionError> {
        Self::try_quantile(xs, 1, 2)
    }

    /// Median with explicit rounding and final conditions.
    ///
    /// # Errors
    ///
    /// As for [Self::try_quantile].
    fn try_median_round(xs: &mut [Self], mode: Rounding) -> Rounded<Self> {
        Self::try_quantile_round(xs, 1, 2, mode)
    }

    /// Median requiring an exactly representable answer.
    ///
    /// # Errors
    ///
    /// As for [Self::try_quantile_exact].
    fn try_median_exact(xs: &mut [Self]) -> Result<Self, ConversionError> {
        Self::try_quantile_exact(xs, 1, 2)
    }
}

/// In-place quantiles with any [`QuantileMethod`]. Selection, validation
/// and final rounding follow the same rules as [`NumQuantile`].
pub trait NumQuantileMethods: NumQuantile {
    /// Quantile under the specified convention with ties to even.
    ///
    /// # Errors
    ///
    /// As for [NumQuantile::try_quantile].
    fn try_quantile_with(
        xs: &mut [Self],
        n: u64,
        d: u64,
        method: QuantileMethod,
    ) -> Result<Self, ConversionError> {
        Ok(Self::try_quantile_with_round(xs, n, d, method, Rounding::HalfEven)?.0)
    }

    /// Quantile under the specified convention with explicit rounding and final flags.
    ///
    /// # Errors
    ///
    /// As for [NumQuantile::try_quantile].
    fn try_quantile_with_round(
        xs: &mut [Self],
        n: u64,
        d: u64,
        method: QuantileMethod,
        mode: Rounding,
    ) -> Rounded<Self>;

    /// Exact quantile under the specified convention.
    ///
    /// # Errors
    ///
    /// As for [NumQuantile::try_quantile_exact].
    fn try_quantile_with_exact(
        xs: &mut [Self],
        n: u64,
        d: u64,
        method: QuantileMethod,
    ) -> Result<Self, ConversionError>;
}

/// One observation or two adjacent observations with reduced positive weights.
enum Selection<'a, T> {
    /// One selected rank.
    At(&'a T),
    /// Lower and upper observations with their respective weights.
    Between(&'a T, &'a T, u128, u128),
}

impl<'a, T> Selection<'a, T> {
    /// Reduce the two interpolation weights before forming either product.
    const fn between(a: &'a T, b: &'a T, r: u128, divisor: u128) -> Self {
        let (u, v, _) = cancel::cancel(divisor - r, r);
        Self::Between(a, b, u, v)
    }
}

/// Validate before partitioning. A fractional rank always has a successor.
fn select<T: NumClassify>(
    xs: &mut [T],
    n: u64,
    d: u64,
    method: QuantileMethod,
) -> Result<Selection<'_, T>, ConversionError> {
    if xs.is_empty() || d == 0 || n > d {
        return Err(ConversionError::Invalid);
    }
    if xs.iter().any(|x| !x.is_finite()) {
        return Err(ConversionError::NonFinite);
    }
    let (i, r, divisor) = method.rank(xs.len() as u64, n, d);
    let (_, a, rest) = xs.select_nth_unstable_by(i as usize, T::total_cmp);
    if r == 0 {
        return Ok(Selection::At(a));
    }
    let b = rest
        .iter()
        .min_by(|x, y| x.total_cmp(y))
        .ok_or(ConversionError::Invalid)?;
    Ok(Selection::between(a, b, r, divisor))
}

/// A coefficient times a 67-bit weight needs at most 323 bits. Sum both
/// terms before division to retain cancellation, guard digits and a sticky bit.
fn interpolate(mut a: Value, mut b: Value, u: u128, v: u128, mode: Rounding) -> Value {
    a.m = product_256(a.m, extend(u));
    b.m = product_256(b.m, extend(v));
    let low = a.e.min(b.e);
    let mut bins = Bins::new(low);
    loop {
        bins.add(a);
        bins.add(b);
        if !bins.advance() {
            break;
        }
    }
    let signs = (1 << u8::from(a.neg)) | (1 << u8::from(b.neg));
    let (head, neg) = bins.finish(signs, mode);
    head.divide_weight(u + v).value(neg, low)
}

/// Expose the same inherent names as other slice reductions.
macro_rules! methods {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $s:i16),+>)? NumQuantile for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_quantile_round(xs: &mut [Self], n: u64, d: u64, mode: Rounding) -> Rounded<Self> {
                Self::try_quantile_with_round(xs, n, d, QuantileMethod::Type7, mode)
            }

            fn try_quantile_exact(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
                Self::try_quantile_with_exact(xs, n, d, QuantileMethod::Type7)
            }
        }

        impl$(<$(const $s:i16),+>)? $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Type 7 quantile at n/d with ties to even. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_quantile].
            pub fn quantile(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
                Self::try_quantile(xs, n, d)
            }
            /// Type 7 quantile at n/d with final conditions. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_quantile_round].
            pub fn quantile_round(xs: &mut [Self], n: u64, d: u64, mode: Rounding) -> Rounded<Self> {
                Self::try_quantile_round(xs, n, d, mode)
            }
            /// Exact type 7 quantile at n/d. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_quantile_exact].
            pub fn quantile_exact(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
                Self::try_quantile_exact(xs, n, d)
            }
            /// Quantile at n/d with a [`QuantileMethod`] and ties to even. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantileMethods::try_quantile_with].
            pub fn quantile_with(xs: &mut [Self], n: u64, d: u64, method: QuantileMethod) -> Result<Self, ConversionError> {
                Self::try_quantile_with(xs, n, d, method)
            }
            /// Quantile at n/d with explicit method, rounding and final flags. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantileMethods::try_quantile_with_round].
            pub fn quantile_with_round(
                xs: &mut [Self], n: u64, d: u64, method: QuantileMethod, mode: Rounding,
            ) -> Rounded<Self> {
                Self::try_quantile_with_round(xs, n, d, method, mode)
            }
            /// Exact quantile at n/d with a [`QuantileMethod`]. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantileMethods::try_quantile_with_exact].
            pub fn quantile_with_exact(xs: &mut [Self], n: u64, d: u64, method: QuantileMethod) -> Result<Self, ConversionError> {
                Self::try_quantile_with_exact(xs, n, d, method)
            }
            /// Quantile of value-frequency pairs at n/d. May reorder pairs.
            ///
            /// # Errors
            ///
            /// See [NumWeightedQuantile::try_weighted_quantile].
            pub fn weighted_quantile(
                xs: &mut [(Self, u64)], n: u64, d: u64, method: QuantileMethod,
            ) -> Result<Self, ConversionError> {
                Self::try_weighted_quantile(xs, n, d, method)
            }
            /// Frequency-weighted quantile with explicit rounding and final flags.
            ///
            /// # Errors
            ///
            /// See [NumWeightedQuantile::try_weighted_quantile_round].
            pub fn weighted_quantile_round(
                xs: &mut [(Self, u64)], n: u64, d: u64, method: QuantileMethod, mode: Rounding,
            ) -> Rounded<Self> {
                Self::try_weighted_quantile_round(xs, n, d, method, mode)
            }
            /// Exact frequency-weighted quantile. May reorder pairs.
            ///
            /// # Errors
            ///
            /// See [NumWeightedQuantile::try_weighted_quantile_exact].
            pub fn weighted_quantile_exact(
                xs: &mut [(Self, u64)], n: u64, d: u64, method: QuantileMethod,
            ) -> Result<Self, ConversionError> {
                Self::try_weighted_quantile_exact(xs, n, d, method)
            }
            /// Median with ties to even. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_median].
            pub fn median(xs: &mut [Self]) -> Result<Self, ConversionError> {
                Self::try_median(xs)
            }
            /// Median with final conditions. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_median_round].
            pub fn median_round(xs: &mut [Self], mode: Rounding) -> Rounded<Self> {
                Self::try_median_round(xs, mode)
            }
            /// Exact median. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_median_exact].
            pub fn median_exact(xs: &mut [Self]) -> Result<Self, ConversionError> {
                Self::try_median_exact(xs)
            }
        }
    };
}

/// Select in the source type before widening only the participating terms.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Apply the same rounding to plain and frequency-weighted ranks.
            fn finish_quantile(selection: Selection<'_, Self>, mode: Rounding) -> Rounded<Self> {
                match selection {
                    Selection::At(a) => Ok((*a, Status::EMPTY)),
                    Selection::Between(a, b, u, v) => {
                        let a = a.finite_value().ok_or(ConversionError::NonFinite)?;
                        let b = b.finite_value().ok_or(ConversionError::NonFinite)?;
                        Self::finish_reduction(interpolate(a, b, u, v, mode), mode)
                    }
                }
            }
        }

        impl$(<$(const $s:i16),+>)? NumQuantileMethods for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_quantile_with_round(
                xs: &mut [Self], n: u64, d: u64, method: QuantileMethod, mode: Rounding,
            ) -> Rounded<Self> {
                Self::finish_quantile(select(xs, n, d, method)?, mode)
            }

            fn try_quantile_with_exact(xs: &mut [Self], n: u64, d: u64, method: QuantileMethod) -> Result<Self, ConversionError> {
                exact!(Self::try_quantile_with_round(xs, n, d, method, Rounding::HalfEven))
            }
        }
        impl$(<$(const $s:i16),+>)? NumWeightedQuantile for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_weighted_quantile_round(
                xs: &mut [(Self, u64)], n: u64, d: u64, method: QuantileMethod, mode: Rounding,
            ) -> Rounded<Self> {
                Self::finish_quantile(select_weighted(xs, n, d, method)?, mode)
            }

            fn try_weighted_quantile_exact(
                xs: &mut [(Self, u64)], n: u64, d: u64, method: QuantileMethod,
            ) -> Result<Self, ConversionError> {
                exact!(Self::try_weighted_quantile_round(xs, n, d, method, Rounding::HalfEven))
            }
        }
        methods!($t$(<$($s),+>)? $(where $prec)?);
    };
}
formats!(bounded);

impl InterchangeContext {
    /// Record final conditions of the in-place type 7 quantile at n/d.
    ///
    /// # Errors
    ///
    /// See [NumQuantile::try_quantile].
    pub fn quantile<T: crate::DecimalInterchange + NumQuantile>(
        &mut self,
        xs: &mut [T],
        n: u64,
        d: u64,
    ) -> Result<T, ConversionError> {
        Ok(self.record(T::try_quantile_round(xs, n, d, self.rounding)?))
    }

    /// Record final conditions of the in-place quantile under the specified convention.
    ///
    /// # Errors
    ///
    /// See [NumQuantileMethods::try_quantile_with].
    pub fn quantile_with<T: crate::DecimalInterchange + NumQuantileMethods>(
        &mut self,
        xs: &mut [T],
        n: u64,
        d: u64,
        method: QuantileMethod,
    ) -> Result<T, ConversionError> {
        Ok(self.record(T::try_quantile_with_round(xs, n, d, method, self.rounding)?))
    }

    /// Record final conditions of the in-place median.
    ///
    /// # Errors
    ///
    /// See [NumQuantile::try_median].
    pub fn median<T: crate::DecimalInterchange + NumQuantile>(
        &mut self,
        xs: &mut [T],
    ) -> Result<T, ConversionError> {
        self.quantile(xs, 1, 2)
    }
}

/// Both radices interpolate with a single context rounding.
#[cfg(feature = "alloc")]
macro_rules! arbitrary {
    ($cx:ident,$ty:ident) => {
        impl $cx {
            /// In-place type 7 quantile at n/d with one context rounding.
            ///
            /// # Errors
            ///
            /// See [NumQuantile::try_quantile]. Exact contexts also reject
            /// nonterminating quotients.
            pub fn quantile(
                &mut self,
                xs: &mut [$ty],
                n: u64,
                d: u64,
            ) -> Result<$ty, ConversionError> {
                self.quantile_with(xs, n, d, QuantileMethod::Type7)
            }

            /// In-place quantile under the specified convention with one context rounding.
            ///
            /// # Errors
            ///
            /// See [Self::quantile].
            pub fn quantile_with(
                &mut self,
                xs: &mut [$ty],
                n: u64,
                d: u64,
                method: QuantileMethod,
            ) -> Result<$ty, ConversionError> {
                self.finish_quantile(select(xs, n, d, method)?)
            }

            /// Apply this context once to the selected observation or interpolation.
            fn finish_quantile(
                &mut self,
                selection: Selection<'_, $ty>,
            ) -> Result<$ty, ConversionError> {
                match selection {
                    Selection::At(a) => Ok(self.round(a)),
                    Selection::Between(a, b, u, v) => {
                        self.weighted_mean(&[a.clone(), b.clone()], &[$ty::from(u), $ty::from(v)])
                    }
                }
            }

            /// In-place median with one context rounding.
            ///
            /// # Errors
            ///
            /// See [Self::quantile].
            pub fn median(&mut self, xs: &mut [$ty]) -> Result<$ty, ConversionError> {
                self.quantile(xs, 1, 2)
            }
        }

        impl NumQuantileMethods for $ty {
            fn try_quantile_with_round(
                xs: &mut [Self],
                n: u64,
                d: u64,
                method: QuantileMethod,
                mode: Rounding,
            ) -> Rounded<Self> {
                let mut cx = $cx::DEFAULT.with_rounding(mode);
                Ok((cx.quantile_with(xs, n, d, method)?, cx.status()))
            }

            fn try_quantile_with_exact(
                xs: &mut [Self],
                n: u64,
                d: u64,
                method: QuantileMethod,
            ) -> Result<Self, ConversionError> {
                let mut cx = $cx::UNLIMITED;
                cx.quantile_with(xs, n, d, method)
            }
        }

        methods!($ty);
    };
}
#[cfg(feature = "alloc")]
use crate::binary::{Context as Binary, Float};
#[cfg(feature = "alloc")]
arbitrary!(Context, Decimal);
#[cfg(feature = "alloc")]
arbitrary!(Binary, Float);
