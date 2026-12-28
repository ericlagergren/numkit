//! Borrowed, mergeable decimal reductions with explicit resource limits.

#[cfg(has_allocator_api)]
use alloc::vec::Vec;

use super::{Bin, Context, ConversionError, Decimal, MAX_PRECISION, Small, Total};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Total) {
    /// Visit every nonzero bin once without moving its coefficient.
    fn active(&self) -> impl Iterator<Item = (i64, &Bin)> {
        self.far
            .iter()
            .map(|(&key, bin)| (key, bin))
            .chain((self.near.n != Small(0)).then_some((self.key, &self.near)))
    }

    /// Check the union of occupied positions before combining coefficients.
    fn merge(
        &mut self,
        other: &Self,
        digits: usize,
        capacity: usize,
    ) -> Result<(), ConversionError> {
        if other.count == 0 {
            return Ok(());
        }
        let count = self.checked_count(other.count, other.e, other.high, digits)?;
        let free = capacity - self.occupied();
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
    fn for_context(&self, cx: &Context) -> Decimal {
        self.clone().leading(cx.p + 4, cx.rounding)
    }
}

/// Common lifecycle for exact terms and exact products.
macro_rules! accumulator {
    ($(#[$doc:meta])* $name:ident) => {
        $(#[$doc])*
        #[derive(Clone, Debug)]
        pub struct $name<#[cfg(has_allocator_api)] A: Allocator = Global> {
            /// Partial coefficients and rounding metadata.
            #[cfg(not(has_allocator_api))]
            total: Total,
            /// Partial coefficients and rounding metadata.
            #[cfg(has_allocator_api)]
            total: Total<A>,
            /// Maximum input place span.
            digits: usize,
            /// Maximum occupied bins.
            capacity: usize,
        }

        impl Default for $name {
            fn default() -> Self { Self::new() }
        }

        impl $name {
            /// Start empty, allowing a span of [`MAX_PRECISION`] places.
            pub const fn new() -> Self {
                Self { total: Total::new(), digits: MAX_PRECISION, capacity: usize::MAX }
            }

            /// Bound the input span and the number of nonzero bins. The span
            /// runs from the finest exponent to the highest adjusted exponent,
            /// inclusive, counting zeros and canceled terms. Each bin groups
            /// 1,024 consecutive exponents, with the first centered on zero.
            /// Products count as one input at their exact exponent and precision.
            ///
            /// # Errors
            ///
            /// Rejects zero limits and spans above [`MAX_PRECISION`].
            pub const fn with_limits(max_digits: usize, max_bins: usize) -> Result<Self, ConversionError> {
                if max_digits == 0 || max_digits > MAX_PRECISION || max_bins == 0 {
                    return Err(ConversionError::Range);
                }
                Ok(Self { total: Total::new(), digits: max_digits, capacity: max_bins })
            }

        }

        impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, $name) {
            /// Store sparse bins in a sorted vector using `allocator` (Rust 1.100+).
            /// Inserting a new exponent group can move later bins. Decimal
            /// coefficients retain their ordinary storage.
            #[cfg(has_allocator_api)]
            pub fn new_in(allocator: A) -> Self {
                Self {
                    total: Total::empty(super::index::Index::Sorted(Vec::new_in(allocator))),
                    digits: MAX_PRECISION,
                    capacity: usize::MAX,
                }
            }

            /// Apply the same bounds as `with_limits` to custom storage.
            ///
            /// # Errors
            ///
            /// Rejects zero limits and spans above [`MAX_PRECISION`].
            #[cfg(has_allocator_api)]
            pub fn with_limits_in(max_digits: usize, max_bins: usize, allocator: A) -> Result<Self, ConversionError> {
                let limits = $name::with_limits(max_digits, max_bins)?;
                let mut result = Self::new_in(allocator);
                result.digits = limits.digits;
                result.capacity = limits.capacity;
                Ok(result)
            }

            /// Accepted terms or pairs, including zeros.
            pub const fn len(&self) -> u64 { self.total.count }

            /// Whether the next input would be the first.
            pub const fn is_empty(&self) -> bool { self.len() == 0 }

            /// Number of exponent bins holding nonzero coefficients.
            pub fn occupied_bins(&self) -> usize { self.total.occupied() }

            /// Combine partial results exactly, leaving the source intact.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] without mutation for count
            /// overflow or if the combined input span or union of occupied
            /// bins before cancellation exceeds the receiver's limits.
            pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
                self.total.merge(&other.total, self.digits, self.capacity)
            }

            /// Round once and update the context's status. The empty result
            /// is positive zero. The accumulator remains available for reuse.
            pub fn finish_round(&self, cx: &mut Context) -> Decimal {
                cx.finish(self.total.for_context(cx), false)
            }

            /// Quantize directly to a signed scale with [`Context::quantize`],
            /// including its precision checks and status flags.
            pub fn finish_to(&self, scale: i64, cx: &mut Context) -> Decimal {
                cx.quantize(&self.total.for_context(cx), scale)
            }
        }
    };
}

accumulator!(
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
    DecimalSum
);

accumulator!(
    /// Exact sum of products of borrowed finite decimals. Neither the
    /// products nor partial sums are rounded before finalization.
    DecimalDot
);

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, DecimalSum) {
    /// Add one finite term.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, count overflow and resource exhaustion without mutation.
    pub fn push(&mut self, x: &Decimal) -> Result<(), ConversionError> {
        self.total.insert(x, self.digits, self.capacity)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, DecimalDot) {
    /// Add the exact product of two finite values.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, count overflow and resource exhaustion without mutation.
    pub fn add_product(&mut self, a: &Decimal, b: &Decimal) -> Result<(), ConversionError> {
        if !a.is_finite() || !b.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        // A nonzero product has at least m+n-1 digits. Check before
        // multiplying coefficients that exceed the caller's work limit.
        if !a.is_zero() && !b.is_zero() && a.precision() + b.precision() - 1 > self.digits {
            return Err(ConversionError::Range);
        }
        let term = Decimal::raw(a.neg ^ b.neg, a.coeff.mul(&b.coeff), a.exp + b.exp);
        self.total.insert(&term, self.digits, self.capacity)
    }
}
