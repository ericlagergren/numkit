//! Borrowed, mergeable decimal reductions with explicit resource limits.

use super::{Bin, Context, ConversionError, Decimal, Small, Total};

mod dot;

pub use dot::DecimalDot;

impl Total {
    /// Visit every nonzero bin once without moving its coefficient.
    pub(super) fn active(&self) -> impl Iterator<Item = (i64, &Bin)> {
        self.far
            .iter()
            .map(|(&key, bin)| (key, bin))
            .chain((self.near.n != Small(0)).then_some((self.key, &self.near)))
    }

    /// Check the union of occupied positions before combining coefficients.
    fn merge(&mut self, other: &Self, limits: Limits) -> Result<(), ConversionError> {
        if other.count == 0 {
            return Ok(());
        }
        let count = self.checked_count(other.count, other.e, other.high, limits.digits)?;
        let free = limits.capacity - self.occupied();
        if other.occupied() > free
            && other
                .active()
                .filter(|(key, _)| !self.has_bin(*key))
                .count()
                > free
        {
            return Err(ConversionError::Range);
        }
        for (key, bin) in other.active() {
            self.bin(key).merge(bin.clone());
        }
        self.signs |= other.signs;
        self.e = self.e.min(other.e);
        self.high = self.high.max(other.high);
        self.count = count;
        Ok(())
    }

    /// A valid quantization or context rounding retains at most p digits.
    /// The leading window preserves the side of every such rounding boundary.
    fn for_context(self, cx: &Context) -> Result<Decimal, ConversionError> {
        if cx.exact {
            self.dense(cx.rounding)
        } else {
            Ok(self.leading(cx.p + 4, cx.rounding))
        }
    }

    /// Finish an owned total at the context precision.
    fn round(self, cx: &mut Context) -> Decimal {
        match self.for_context(cx) {
            Ok(x) => cx.finish(x, false),
            Err(_) => cx.limit(),
        }
    }

    /// Finish an owned total at the requested scale.
    fn quantize(self, scale: i64, cx: &mut Context) -> Decimal {
        match self.for_context(cx) {
            Ok(x) => cx.quantize(&x, scale),
            Err(_) => cx.limit(),
        }
    }
}

/// Bounds on the accepted input span and occupied bins.
#[derive(Clone, Copy, Debug)]
struct Limits {
    /// Maximum input place span. Sparse positions need not fit usize.
    digits: u64,
    /// Maximum occupied bins.
    capacity: usize,
}

impl Limits {
    /// Limits covering the full range of the sparse accumulator.
    const UNBOUNDED: Self = Self {
        digits: u64::MAX,
        capacity: usize::MAX,
    };

    /// Validate the caller’s explicit limits.
    const fn new(max_digits: usize, max_bins: usize) -> Result<Self, ConversionError> {
        if max_digits == 0 || max_bins == 0 {
            return Err(ConversionError::Range);
        }
        Ok(Self {
            digits: max_digits as u64,
            capacity: max_bins,
        })
    }
}

/// Exact sum of borrowed finite decimals, rounded once at finalization.
///
/// ```
/// use numkit::{Context, Decimal, DecimalSum};
/// let mut sum = DecimalSum::new();
/// sum.push(&Decimal::new(1, -5000))?;
/// sum.push(&Decimal::ONE)?;
/// sum.push(&Decimal::new(-1, -5000))?;
/// let mut cx = Context::new(5)?;
/// assert_eq!(sum.finish_round(&mut cx), Decimal::ONE);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct DecimalSum {
    /// Partial coefficients and rounding metadata.
    total: Total,
    /// Resource limits on the accepted terms.
    limits: Limits,
}

impl Default for DecimalSum {
    fn default() -> Self {
        Self::new()
    }
}

impl DecimalSum {
    /// Start empty without limits. See [`Self::with_limits`] for
    /// untrusted inputs.
    pub const fn new() -> Self {
        Self {
            total: Total::new(),
            limits: Limits::UNBOUNDED,
        }
    }

    /// Bound the input span and the number of nonzero bins. The span
    /// runs from the finest exponent to the highest adjusted exponent,
    /// inclusive, counting zeros and canceled terms. Each bin groups
    /// 1,024 consecutive exponents, with the first centered on zero.
    ///
    /// # Errors
    /// Rejects zero limits.
    pub const fn with_limits(max_digits: usize, max_bins: usize) -> Result<Self, ConversionError> {
        match Limits::new(max_digits, max_bins) {
            Ok(limits) => Ok(Self {
                total: Total::new(),
                limits,
            }),
            Err(err) => Err(err),
        }
    }

    /// Accepted terms, including zeros.
    pub const fn len(&self) -> u64 {
        self.total.count
    }

    /// Whether the next input would be the first.
    pub const fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of exponent bins holding nonzero coefficients.
    pub fn occupied_bins(&self) -> usize {
        self.total.occupied()
    }

    /// Combine partial results exactly, leaving the source intact.
    ///
    /// # Errors
    /// Returns [`ConversionError::Range`] without mutation for count
    /// overflow or if the combined input span or union of occupied
    /// bins before cancellation exceeds the receiver's limits.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        self.total.merge(&other.total, self.limits)
    }

    /// Round once and update the context's status. The empty result
    /// is positive zero. The accumulator remains available for reuse.
    pub fn finish_round(&self, cx: &mut Context) -> Decimal {
        self.total.clone().round(cx)
    }

    /// Quantize directly to a signed scale with [`Context::quantize`],
    /// including its precision checks and status flags.
    pub fn finish_to(&self, scale: i64, cx: &mut Context) -> Decimal {
        self.total.clone().quantize(scale, cx)
    }

    /// Add one finite term.
    ///
    /// # Errors
    /// Rejects nonfinite inputs, count overflow and resource exhaustion without mutation.
    pub fn push(&mut self, x: &Decimal) -> Result<(), ConversionError> {
        self.total
            .insert(x, self.limits.digits, self.limits.capacity)
    }
}
