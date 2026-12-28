//! Reverse square with stack-only comparisons for all bounded endpoints.

use core::cmp::Ordering;

use super::{ConversionError, ExtendedInterval, Rounding, Work, preimage};
use crate::{
    IntervalEndpoint,
    bounded::{Value, product_256},
    extended::quotient::exact,
    fixed::fused_sum,
};

impl<T: IntervalEndpoint> Work<T> for () {
    type Product = Value;

    fn compare_square(
        &mut self,
        x: &T,
        t: &T,
        cache: &mut Option<Value>,
    ) -> Result<Ordering, ConversionError> {
        if x.is_zero() {
            return T::ORIGIN.partial_cmp(t).ok_or(ConversionError::Invalid);
        }
        if t.is_zero() {
            return Ok(Ordering::Greater);
        }
        let square = if let Some(s) = *cache {
            s
        } else {
            let x = exact(*x)?;
            let s = Value::new(false, product_256(x.m, x.m), 2 * x.e);
            *cache = Some(s);
            s
        };
        let t = exact(*t)?;
        // Do not align across an arbitrary runtime scale gap. When
        // leading positions agree, alignment spans at most 154 digits
        // and fused_sum retains both exact coefficients.
        let order = square.adjusted().cmp(&t.adjusted());
        if order != Ordering::Equal {
            return Ok(order);
        }
        let minus = Value::new(true, t.m, t.e);
        Ok(fused_sum(square, minus, false).compare_zero())
    }

    fn given(&mut self, x: &T, _: Rounding) -> Result<T, ConversionError> {
        Ok(*x)
    }

    fn root(&mut self, t: &T, mode: Rounding) -> Result<T, ConversionError> {
        t.root_bound(mode)
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Enclose the hull of all real x whose squares belong to `self`.
    /// Every valid result has [`crate::Decoration::Trv`]. Only the
    /// outer boundaries need to be representable.
    ///
    /// ```
    /// use numkit::{Decoration, ExtendedInterval as I, Fixed32};
    /// let n = Fixed32::<0>::from_raw;
    /// let c = I::new(Some(n(2)), Some(n(4)));
    /// let h = I::new(Some(n(-2)), Some(n(2)));
    /// assert_eq!(c.try_square_rev()?, h.weaken(Decoration::Trv));
    /// let x = I::new(Some(n(1)), Some(n(1)));
    /// assert!(c.try_square_rev_in(x)?.is_empty());
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The directed magnitude of a required finite root must fit the
    /// endpoint format before any reflection.
    pub fn try_square_rev(self) -> Result<Self, ConversionError> {
        self.try_square_rev_in(Self::entire())
    }

    /// Enclose the hull of all x in `domain` whose squares belong to
    /// `self`. Clip each exact component before taking the hull and
    /// rounding outward. NaI propagates. Every valid result has
    /// [`crate::Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::try_square_rev`] apply.
    pub fn try_square_rev_in(self, domain: Self) -> Result<Self, ConversionError> {
        Ok(preimage(&self, &domain, false, &mut ())?.0)
    }

    /// Enclose the sign components in increasing order even if their
    /// rounded boundaries meet. See [`Self::try_square_rev_to_pair_in`]
    /// for the empty and NaI conventions.
    ///
    /// # Errors
    ///
    /// Both inner and outer boundaries have the representability
    /// requirements of [`Self::try_square_rev`].
    pub fn try_square_rev_to_pair(self) -> Result<(Self, Self), ConversionError> {
        self.try_square_rev_to_pair_in(Self::entire())
    }

    /// Enclose the exact components inside `domain`. Return a sole
    /// component first, followed by empty. An empty intersection gives
    /// two empty intervals. Either NaI yields two NaIs. All valid
    /// components have [`crate::Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Each retained finite boundary must satisfy the restrictions of
    /// [`Self::try_square_rev`].
    pub fn try_square_rev_to_pair_in(self, domain: Self) -> Result<(Self, Self), ConversionError> {
        preimage(&self, &domain, true, &mut ())
    }
}
