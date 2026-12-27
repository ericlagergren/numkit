//! In-place order statistics with exact fractional ranks.

use super::{Bins, Rounded};
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DecimalClassify,
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, InterchangeContext, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
    bounded::{Value, product_256},
    cancel,
    traits::{decompose::formats, integer::extend},
};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal};

/// Hyndman–Fan type 7 quantiles. For a sample of length n, take the
/// zero-based rank (n − 1) × numerator / denominator. Interpolate linearly
/// between adjacent ranks and round only the result. The median uses 1/2.
///
/// Selection partitions the caller's slice in place using
/// [total order](DecimalClassify::total_cmp), including signed zeros and
/// the exponents of equal values. An integral rank selects the observation
/// directly. Bounded formats keep its representation without raising flags.
/// With `alloc`, `Decimal` uses the default context for rounded calls,
/// including integral ranks, and unlimited precision for exact calls.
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
pub trait DecimalQuantile: Sized {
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

/// One observation or two adjacent observations with reduced positive weights.
enum Selection<'a, T> {
    /// Integral rank.
    At(&'a T),
    /// Lower and upper observations with their respective weights.
    Between(&'a T, &'a T, u64, u64),
}

/// All supported slice lengths fit u64, so the product fits u128. A valid
/// rank cannot exceed len - 1, and equality implies a zero remainder.
fn select<T: DecimalClassify>(
    xs: &mut [T],
    n: u64,
    d: u64,
) -> Result<Selection<'_, T>, ConversionError> {
    if xs.is_empty() || d == 0 || n > d {
        return Err(ConversionError::Invalid);
    }
    if xs.iter().any(|x| !x.is_finite()) {
        return Err(ConversionError::NonFinite);
    }
    let rank = (xs.len() - 1) as u128 * u128::from(n);
    let i = (rank / u128::from(d)) as usize;
    let r = (rank % u128::from(d)) as u64;
    let (_, a, rest) = xs.select_nth_unstable_by(i, T::total_cmp);
    if r == 0 {
        return Ok(Selection::At(a));
    }
    let b = rest
        .iter()
        .min_by(|x, y| x.total_cmp(y))
        .ok_or(ConversionError::Invalid)?;
    let g = cancel::word(r, d);
    Ok(Selection::Between(a, b, (d - r) / g, r / g))
}

/// A coefficient times a u64 needs at most 320 bits. Sum both terms
/// before dividing by the weight sum, which is at most the original
/// denominator. The mean kernel retains guard digits and a sticky bit.
fn interpolate(mut a: Value, mut b: Value, u: u64, v: u64, mode: Rounding) -> Value {
    a.m = product_256(a.m, extend(u128::from(u)));
    b.m = product_256(b.m, extend(u128::from(v)));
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
    head.divide(u + v).value(neg, low)
}

/// Expose the same inherent names as other slice reductions.
macro_rules! methods {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $s:i16),+>)? $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            /// Type 7 quantile at n/d with ties to even. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [DecimalQuantile::try_quantile].
            pub fn quantile(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
                Self::try_quantile(xs, n, d)
            }
            /// Type 7 quantile at n/d with final conditions. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [DecimalQuantile::try_quantile_round].
            pub fn quantile_round(xs: &mut [Self], n: u64, d: u64, mode: Rounding) -> Rounded<Self> {
                Self::try_quantile_round(xs, n, d, mode)
            }
            /// Exact type 7 quantile at n/d. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [DecimalQuantile::try_quantile_exact].
            pub fn quantile_exact(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
                Self::try_quantile_exact(xs, n, d)
            }
            /// Median with ties to even. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [DecimalQuantile::try_median].
            pub fn median(xs: &mut [Self]) -> Result<Self, ConversionError> {
                Self::try_median(xs)
            }
            /// Median with final conditions. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [DecimalQuantile::try_median_round].
            pub fn median_round(xs: &mut [Self], mode: Rounding) -> Rounded<Self> {
                Self::try_median_round(xs, mode)
            }
            /// Exact median. May reorder xs.
            ///
            /// # Errors
            ///
            /// See [DecimalQuantile::try_median_exact].
            pub fn median_exact(xs: &mut [Self]) -> Result<Self, ConversionError> {
                Self::try_median_exact(xs)
            }
        }
    };
}

/// Select in the source type before widening only the participating terms.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? DecimalQuantile for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn try_quantile_round(xs: &mut [Self], n: u64, d: u64, mode: Rounding) -> Rounded<Self> {
                match select(xs, n, d)? {
                    Selection::At(a) => Ok((*a, Status::EMPTY)),
                    Selection::Between(a, b, u, v) => {
                        let a = a.finite_value().ok_or(ConversionError::NonFinite)?;
                        let b = b.finite_value().ok_or(ConversionError::NonFinite)?;
                        Self::finish_reduction(interpolate(a, b, u, v, mode), mode)
                    }
                }
            }

            fn try_quantile_exact(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
                exact!(Self::try_quantile_round(xs, n, d, Rounding::HalfEven))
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
    /// See [DecimalQuantile::try_quantile].
    pub fn quantile<T: crate::DecimalInterchange + DecimalQuantile>(
        &mut self,
        xs: &mut [T],
        n: u64,
        d: u64,
    ) -> Result<T, ConversionError> {
        Ok(self.record(T::try_quantile_round(xs, n, d, self.rounding)?))
    }

    /// Record final conditions of the in-place median.
    ///
    /// # Errors
    ///
    /// See [DecimalQuantile::try_median].
    pub fn median<T: crate::DecimalInterchange + DecimalQuantile>(
        &mut self,
        xs: &mut [T],
    ) -> Result<T, ConversionError> {
        self.quantile(xs, 1, 2)
    }
}

#[cfg(feature = "alloc")]
impl Context {
    /// In-place type 7 quantile at n/d with one context rounding.
    ///
    /// # Errors
    ///
    /// See [DecimalQuantile::try_quantile]. Exact contexts also reject
    /// nonterminating quotients.
    pub fn quantile(
        &mut self,
        xs: &mut [Decimal],
        n: u64,
        d: u64,
    ) -> Result<Decimal, ConversionError> {
        match select(xs, n, d)? {
            Selection::At(a) => Ok(self.round(a)),
            Selection::Between(a, b, u, v) => self.weighted_mean(
                &[a.clone(), b.clone()],
                &[Decimal::from(u), Decimal::from(v)],
            ),
        }
    }

    /// In-place median with one context rounding.
    ///
    /// # Errors
    ///
    /// See [Self::quantile].
    pub fn median(&mut self, xs: &mut [Decimal]) -> Result<Decimal, ConversionError> {
        self.quantile(xs, 1, 2)
    }
}

#[cfg(feature = "alloc")]
impl DecimalQuantile for Decimal {
    fn try_quantile_round(xs: &mut [Self], n: u64, d: u64, mode: Rounding) -> Rounded<Self> {
        let mut cx = Context::DEFAULT.with_rounding(mode);
        Ok((cx.quantile(xs, n, d)?, cx.status()))
    }

    fn try_quantile_exact(xs: &mut [Self], n: u64, d: u64) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        cx.quantile(xs, n, d)
    }
}

#[cfg(feature = "alloc")]
methods!(Decimal);
