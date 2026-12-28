//! Reverse absolute value by exact reflection and intersection.

use super::{ConversionError, Decoration, ExtendedInterval};
#[cfg(feature = "alloc")]
use crate::{
    Context, Decimal,
    Rounding::{Ceiling, Floor},
    interval::directed,
};
use crate::{DecimalArithmetic, DecimalConvert};

impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Exact hull of all real x whose absolute values belong to `self`.
    /// Every valid result has [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Decoration, ExtendedInterval as I, Fixed32};
    /// let n = Fixed32::<0>::from_raw;
    /// let c = I::new(Some(n(2)), Some(n(4)));
    /// let x = I::new(Some(n(-1)), Some(n(3)));
    /// let h = I::new(Some(n(-4)), Some(n(4)));
    /// assert_eq!(c.try_abs_rev()?, h.weaken(Decoration::Trv));
    /// let right = I::new(Some(n(2)), Some(n(3)));
    /// assert_eq!(c.try_abs_rev_in(x)?, right.weaken(Decoration::Trv));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A reflected nonnegative endpoint must be representable.
    pub fn try_abs_rev(self) -> Result<Self, ConversionError> {
        self.try_abs_rev_in(Self::entire())
    }

    /// Exact hull of all x in `domain` whose absolute values belong to
    /// `self`. Intersect before taking the hull. Every valid result has
    /// [`Decoration::Trv`]. NaI in either operand gives NaI.
    ///
    /// # Errors
    ///
    /// A reflected nonnegative endpoint must be representable.
    pub fn try_abs_rev_in(self, domain: Self) -> Result<Self, ConversionError> {
        let (left, right) = self.try_abs_rev_to_pair_in(domain)?;
        Ok(left.hull(right))
    }

    /// Exact components of the reverse absolute value. Return them in
    /// increasing order, with a trailing empty if there is only one.
    /// See [`Self::try_abs_rev_to_pair_in`] for decorations and NaI.
    ///
    /// # Errors
    ///
    /// A reflected nonnegative endpoint must be representable.
    pub fn try_abs_rev_to_pair(self) -> Result<(Self, Self), ConversionError> {
        self.try_abs_rev_to_pair_in(Self::entire())
    }

    /// Exact components of all x in `domain` whose absolute values
    /// belong to `self`. A target containing zero gives at most one
    /// component. Put a sole survivor first, followed by empty.
    /// No solution gives two empty intervals. Every valid result has
    /// [`Decoration::Trv`]. Either NaI gives two NaIs.
    ///
    /// # Errors
    ///
    /// A reflected nonnegative endpoint must be representable. Negative
    /// fixed-point minima in either operand never need to be negated.
    pub fn try_abs_rev_to_pair_in(self, domain: Self) -> Result<(Self, Self), ConversionError> {
        if self.is_nai() || domain.is_nai() {
            return Ok((Self::nai(), Self::nai()));
        }
        let empty = (Self::empty(), Self::empty());
        let Some((lo, hi)) = self.bounds else {
            return Ok(empty);
        };
        if domain.is_empty() {
            return Ok(empty);
        }
        // Discard a strictly negative target. A signed zero gives the
        // outer boundaries −0 and +0 before domain intersection.
        let hi = match hi {
            Some(h) if h.is_sign_negative() && !h.is_zero() => return Ok(empty),
            Some(h) if h.is_sign_negative() => Some(h.try_neg()?),
            other => other,
        };
        let reflected = hi.as_ref().map(DecimalArithmetic::try_neg).transpose()?;
        let domain = domain.capped(Decoration::Trv);
        let Some(l) = lo.filter(|x| !x.is_sign_negative() && !x.is_zero()) else {
            let single = domain.intersection(Self::new(reflected, hi));
            return Ok((single, Self::empty()));
        };
        let negative = Self::new(reflected, Some(l.try_neg()?));
        let positive = Self::new(Some(l), hi);
        let left = domain.clone().intersection(negative);
        let right = domain.intersection(positive);
        Ok(if left.is_empty() {
            (right, left)
        } else {
            (left, right)
        })
    }
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Apply caller limits to one already clipped, trivial component.
    fn round_abs_component(self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self);
        };
        let mut bound = |v: &Decimal, mode| directed(cx, mode, |c| c.round(v));
        let lo = lo.map(|v| bound(v, Floor)).transpose()?;
        let hi = hi.map(|v| bound(v, Ceiling)).transpose()?;
        Ok(Self::new(lo, hi).capped(Decoration::Trv))
    }

    /// Round the exact hull from [`Self::try_abs_rev`] outward.
    ///
    /// # Errors
    ///
    /// All selected finite bounds must fit the context.
    pub fn abs_rev_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.abs_rev_in_with(&Self::entire(), cx)
    }

    /// Round the exact hull from [`Self::try_abs_rev_in`] outward.
    /// Rounding can widen the result beyond `domain`.
    ///
    /// # Errors
    ///
    /// All selected finite bounds must fit the context.
    pub fn abs_rev_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        self.clone()
            .try_abs_rev_in(domain.clone())?
            .round_abs_component(cx)
    }

    /// Round the components from [`Self::try_abs_rev_to_pair`] outward.
    /// A rounded endpoint touching zero does not join disjoint components.
    ///
    /// # Errors
    ///
    /// All selected finite bounds must fit the context.
    pub fn abs_rev_to_pair_with(&self, cx: &mut Context) -> Result<(Self, Self), ConversionError> {
        self.abs_rev_to_pair_in_with(&Self::entire(), cx)
    }

    /// Round the components from [`Self::try_abs_rev_to_pair_in`] outward.
    /// Rounding can widen the result beyond `domain`. Keep exact components
    /// separate even if their rounded enclosures meet.
    ///
    /// # Errors
    ///
    /// All selected finite bounds must fit the context.
    pub fn abs_rev_to_pair_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        let (a, b) = self.clone().try_abs_rev_to_pair_in(domain.clone())?;
        Ok((a.round_abs_component(cx)?, b.round_abs_component(cx)?))
    }
}
