//! Merge exact partial results. A cap checks the stored result of an
//! operation after reduction, leaving the previous result intact on error.

use alloc::borrow::Cow;

use super::{Coeff, Rational, Repr};
use crate::ConversionError;

/// Borrowable identities while an empty destination retains its storage.
static ZERO: Rational = Rational::ZERO;
/// The empty product.
static ONE: Rational = Rational::ONE;

/// Copy a promoted magnitude into the previous allocation when possible.
fn copy_coefficient(dst: &mut Coeff, src: &Coeff) {
    match (dst, src) {
        (Coeff::Large(x), Coeff::Large(y)) => x.clone_from(y),
        (x, y) => *x = y.clone(),
    }
}

/// Reuse matching representations after a reset. The copied value already
/// has canonical representation and does not need another reduction.
fn copy_value(dst: &mut Rational, src: &Rational) {
    match (&mut dst.0, &src.0) {
        (Repr::Input(s, x), Repr::Input(t, y)) => {
            *s = *t;
            x.clone_from(y);
        }
        (Repr::Block(s, x), Repr::Block(t, y)) => {
            *s = *t;
            x.clone_from(y);
        }
        (Repr::General(x), Repr::General(y)) => {
            x.neg = y.neg;
            copy_coefficient(&mut x.n, &y.n);
            copy_coefficient(&mut x.d, &y.d);
        }
        _ => *dst = src.clone(),
    }
}

/// Count the significant bits without allocating a big integer.
pub(super) fn bits(mut words: impl DoubleEndedIterator<Item = u64> + ExactSizeIterator) -> u64 {
    match words.next_back() {
        Some(high) => words.len() as u64 * 64 + u64::from(64 - high.leading_zeros()),
        None => 0,
    }
}

impl Rational {
    /// Check both reduced components without allocating a big integer.
    pub(crate) fn check_bits(&self, limit: u64) -> Result<(), ConversionError> {
        if bits(self.numerator_limbs()) > limit || bits(self.denominator_limbs()) > limit {
            return Err(ConversionError::Range);
        }
        Ok(())
    }
}

/// Generate separate types so only reductions with the same operation
/// can be merged. A zero internal limit means unlimited.
macro_rules! reduction {
    ($name:ident, $identity:ident, $op:tt, $assign:tt, $description:literal) => {
        #[doc = $description]
        /// The default accumulator has no component cap. Merge exact
        /// partitions in any order. A configured cap can reject an
        /// intermediate even if a later term would cancel it.
        #[derive(Debug, Clone)]
        pub struct $name {
            /// Last result or storage retained by clear.
            current: Rational,
            /// Whether the stored result belongs to this reduction.
            active: bool,
            /// Maximum bits in either magnitude, or zero for no cap.
            limit: u64,
        }

        impl Default for $name {
            fn default() -> Self {
                Self { current: Rational::$identity, active: false, limit: 0 }
            }
        }

        impl $name {
            /// Limit both the absolute numerator and the denominator
            /// of each stored result after cancellation. This does not
            /// limit the temporary storage needed for exact arithmetic.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Invalid`] for a zero limit.
            pub const fn with_max_bits(limit: u64) -> Result<Self, ConversionError> {
                if limit == 0 {
                    return Err(ConversionError::Invalid);
                }
                Ok(Self { current: Rational::$identity, active: false, limit })
            }

            /// Borrow the exact result, or the identity when empty.
            pub const fn value(&self) -> &Rational {
                if self.active { &self.current } else { &$identity }
            }

            /// Consume the accumulator without copying the result.
            pub fn into_inner(self) -> Rational {
                if self.active { self.current } else { Rational::$identity }
            }

            /// Reset to the identity, retaining the previous destination
            /// for reuse. Subsequent arithmetic may still allocate.
            pub const fn clear(&mut self) {
                self.active = false;
            }

            /// Combine with a partial result under the receiving limit.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] without changing the
            /// destination if the merged result exceeds its cap.
            pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
                if other.active {
                    self.combine(Cow::Borrowed(&other.current))?;
                }
                Ok(())
            }

            /// Transfer an owned first term or copy a borrowed one.
            /// Only capped updates require a separate candidate.
            fn combine(&mut self, term: Cow<'_, Rational>) -> Result<(), ConversionError> {
                // The additive identity fits every cap. Leave a cleared
                // destination available for the first nonzero term, and
                // never skip zero in a multiplicative reduction.
                if Rational::$identity.zero() && term.zero() {
                    return Ok(());
                }
                if !self.active {
                    if self.limit != 0 {
                        term.check_bits(self.limit)?;
                    }
                    match term {
                        Cow::Borrowed(x) => copy_value(&mut self.current, x),
                        Cow::Owned(x) => self.current = x,
                    }
                    self.active = true;
                } else if self.limit == 0 {
                    self.current $assign term.as_ref();
                } else {
                    let next = &self.current $op term.as_ref();
                    next.check_bits(self.limit)?;
                    self.current = next;
                }
                Ok(())
            }
        }
    };
}

reduction!(RationalSum,ZERO,+,+=,"Reusable exact sum of rationals. The empty sum is zero.");
reduction!(RationalProduct,ONE,*,*=,"Reusable exact product of rationals. The empty product is one.");
reduction!(RationalDot,ZERO,+,+=,"Reusable exact dot product of rational vectors. The empty dot product is zero.");

/// Accept individual factors and summands, including owned first terms.
macro_rules! push {
    ($name:ident) => {
        impl $name {
            /// Include a borrowed term in the reduction.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] without changing the
            /// destination if the reduced result exceeds its cap.
            pub fn push(&mut self, term: &Rational) -> Result<(), ConversionError> {
                self.combine(Cow::Borrowed(term))
            }

            /// Include an owned term, reusing its storage when empty.
            ///
            /// # Errors
            ///
            /// As for [`Self::push`].
            pub fn push_owned(&mut self, term: Rational) -> Result<(), ConversionError> {
                self.combine(Cow::Owned(term))
            }
        }
    };
}
push!(RationalSum);
push!(RationalProduct);

impl RationalDot {
    /// Add the exact product of two terms.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] without changing the destination
    /// if the reduced result exceeds its cap.
    #[inline]
    pub fn add_product(&mut self, x: &Rational, y: &Rational) -> Result<(), ConversionError> {
        if x.zero() || y.zero() {
            return Ok(());
        }
        // A unit weight lets combine reuse the retained destination or
        // borrow the factor for addition. Apply the usual result cap.
        // Reduced +1 always has native components.
        let unit = |t: &Rational| matches!(t.0, Repr::Native(false, 1, 1));
        let term = if unit(y) {
            Cow::Borrowed(x)
        } else if unit(x) {
            Cow::Borrowed(y)
        } else {
            Cow::Owned(x * y)
        };
        self.combine(term)
    }

    /// Add a complete dot product. Check the cap on the final result of
    /// the batch, so opposite terms can cancel before the check.
    ///
    /// # Errors
    ///
    /// Unequal lengths return [`ConversionError::Invalid`]. Exceeding
    /// the cap returns [`ConversionError::Range`]. Both preserve the
    /// original destination.
    ///
    /// ```
    /// use numkit::{Rational, RationalDot};
    /// let half = Rational::new(1, 2)?;
    /// let mut dot = RationalDot::default();
    /// dot.add_products(&[Rational::ONE, half.clone()], &[half, Rational::ONE])?;
    /// assert_eq!(dot.into_inner(), Rational::ONE);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn add_products(
        &mut self,
        left: &[Rational],
        right: &[Rational],
    ) -> Result<(), ConversionError> {
        if left.len() != right.len() {
            return Err(ConversionError::Invalid);
        }
        if self.limit == 0 {
            for (x, y) in left.iter().zip(right) {
                self.add_product(x, y)?;
            }
        } else if !left.is_empty() {
            // Apply the receiver's cap only after all cancellations.
            let mut partial = Self::default();
            for (x, y) in left.iter().zip(right) {
                partial.add_product(x, y)?;
            }
            self.combine(Cow::Owned(partial.into_inner()))?;
        }
        Ok(())
    }
}
