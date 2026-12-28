//! Directed real roots and reciprocal roots of decimal intervals.

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Interval, Rounding, directed};
use crate::{Decoration, ExtendedInterval};

/// Evaluate a single finite root in the specified direction.
fn root(x: &Decimal, n: u32, mode: Rounding, cx: &mut Context) -> Result<Decimal, ConversionError> {
    directed(cx, mode, |c| c.nth_root(x, n))
}

/// A reciprocal root decreases on each sign branch. A missing upper
/// input gives a lower limit of +0, a missing lower input an upper
/// limit of −0. Never round the ordinary root before reciprocating it.
fn reciprocal(
    x: Option<&Decimal>,
    n: u32,
    mode: Rounding,
    cx: &mut Context,
) -> Result<Decimal, ConversionError> {
    directed(cx, mode, |c| match x {
        Some(x) => c.recip_nth_root(x, n),
        None => c.round(&Decimal::ZERO.with_sign(mode == Ceiling)),
    })
}

impl Interval<Decimal> {
    /// Enclose the real nth root, increasing on its domain. Odd degrees
    /// allow negative inputs. Both signs of zero survive.
    ///
    /// # Errors
    ///
    /// A zero degree or an even root of any negative value gives
    /// [`ConversionError::Invalid`]. Finite nonzero bounds have the
    /// degree (1,024) and storage limits of [`Context::nth_root`].
    /// Overflow or insufficient storage gives [`ConversionError::Range`].
    /// An exact context rejects irrational bounds.
    pub fn nth_root_with(&self, n: u32, cx: &mut Context) -> Result<Self, ConversionError> {
        if n == 0 || (n.is_multiple_of(2) && self.lo < Decimal::ZERO) {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            root(&self.lo, n, Floor, cx)?,
            root(&self.hi, n, Ceiling, cx)?,
        )
    }

    /// Enclose the real cube root. See [`Self::nth_root_with`].
    ///
    /// # Errors
    ///
    /// The endpoints must fit the context and the integer root budget.
    pub fn cbrt_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.nth_root_with(3, cx)
    }

    /// Enclose the reciprocal of the real nth root in one rounding
    /// per endpoint, even if the ordinary root would overflow.
    ///
    /// # Errors
    ///
    /// The domain restrictions of [`Self::nth_root_with`] apply. A
    /// zero in the remaining domain gives [`ConversionError::DivisionByZero`].
    /// Bounds must fit [`Context::recip_nth_root`], including its
    /// restrictions on nonterminating reciprocals in an exact context.
    pub fn recip_nth_root_with(&self, n: u32, cx: &mut Context) -> Result<Self, ConversionError> {
        if n == 0 || (n.is_multiple_of(2) && self.lo < Decimal::ZERO) {
            return Err(ConversionError::Invalid);
        }
        if self.contains_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        Self::new(
            reciprocal(Some(&self.hi), n, Floor, cx)?,
            reciprocal(Some(&self.lo), n, Ceiling, cx)?,
        )
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose the real nth root. Even degrees discard negative
    /// inputs, weakening the decoration to [`Decoration::Trv`] when
    /// clipping occurs. Odd degrees preserve both unbounded sides.
    ///
    /// # Errors
    ///
    /// After NaI and empty propagation, a zero degree gives
    /// [`ConversionError::Invalid`]. The finite bounds that remain
    /// must satisfy [`Interval::nth_root_with`].
    pub fn nth_root_with(&self, n: u32, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if n == 0 {
            return Err(ConversionError::Invalid);
        }
        let even = n.is_multiple_of(2);
        if even && hi.is_some_and(|x| *x < Decimal::ZERO) {
            return Ok(Self::empty());
        }
        let (lower, d) = if even && lo.is_none_or(|x| *x < Decimal::ZERO) {
            // When only the upper zero remains, keep its sign and scale.
            let zero = Decimal::ZERO;
            let boundary = hi.filter(|x| x.is_zero()).unwrap_or(&zero);
            (Some(root(boundary, n, Floor, cx)?), Decoration::Trv)
        } else {
            (
                lo.map(|x| root(x, n, Floor, cx)).transpose()?,
                self.decoration(),
            )
        };
        let upper = hi.map(|x| root(x, n, Ceiling, cx)).transpose()?;
        Ok(Self::new(lower, upper).weaken(d))
    }

    /// Enclose the real cube root. See [`Self::nth_root_with`].
    ///
    /// # Errors
    ///
    /// The finite endpoints must fit the context and integer root budget.
    pub fn cbrt_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.nth_root_with(3, cx)
    }

    /// Enclose reciprocal nth roots on the valid part of this set.
    /// Exclude zero and, for even degrees, negative inputs. Discarding
    /// any input weakens the decoration to [`Decoration::Trv`].
    /// Only finite boundaries of the hull need to be computed.
    ///
    /// # Errors
    ///
    /// After NaI and empty propagation, a zero degree gives
    /// [`ConversionError::Invalid`]. Required finite endpoints must
    /// fit the context and the limits of [`Context::recip_nth_root`].
    pub fn recip_nth_root_with(&self, n: u32, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.reciprocal_roots(n, false, cx)?.0)
    }

    /// Enclose the reciprocal roots as two ordered rays when the
    /// rounded enclosures are disjoint, preserving the gap omitted by
    /// the hull in [`Self::recip_nth_root_with`].
    /// The optional ray is absent for empty, NaI and connected results.
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(Decimal::from(-8)), Some(Decimal::ONE));
    /// let (left, right) = x.recip_nth_root_split_with(3, &mut Context::new(6)?)?;
    /// assert_eq!(left.into_bounds(), Some((None, Some(Decimal::new(-5, 1)))));
    /// assert_eq!(right.unwrap().into_bounds(), Some((Some(Decimal::ONE), None)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::recip_nth_root_with`] apply to
    /// every finite component boundary, including the edges of a gap.
    pub fn recip_nth_root_split_with(
        &self,
        n: u32,
        cx: &mut Context,
    ) -> Result<(Self, Option<Self>), ConversionError> {
        self.reciprocal_roots(n, true, cx)
    }

    /// Separate the two sides of a pole before rounding the inner
    /// edges. Each side is unbounded towards the pole.
    fn reciprocal_roots(
        &self,
        n: u32,
        split: bool,
        cx: &mut Context,
    ) -> Result<(Self, Option<Self>), ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok((self.clone(), None));
        };
        if n == 0 {
            return Err(ConversionError::Invalid);
        }
        let negative = !n.is_multiple_of(2) && lo.is_none_or(|x| *x < Decimal::ZERO);
        let positive = hi.is_none_or(|x| *x > Decimal::ZERO);
        if !negative && !positive {
            return Ok((Self::empty(), None));
        }
        if !self.contains(Decimal::ZERO) {
            let a = reciprocal(hi, n, Floor, cx)?;
            let b = reciprocal(lo, n, Ceiling, cx)?;
            return Ok((Self::new(Some(a), Some(b)).weaken(self.decoration()), None));
        }
        let d = Decoration::Trv;
        if negative && positive && (!split || (lo.is_none() && hi.is_none())) {
            return Ok((Self::entire().weaken(d), None));
        }
        let a = if positive {
            Some(reciprocal(hi, n, Floor, cx)?)
        } else {
            None
        };
        let b = if negative {
            Some(reciprocal(lo, n, Ceiling, cx)?)
        } else {
            None
        };
        match (a, b) {
            (Some(a), Some(b)) if b < a => Ok((
                Self::new(None, Some(b)).weaken(d),
                Some(Self::new(Some(a), None).weaken(d)),
            )),
            (Some(_), Some(_)) => Ok((Self::entire().weaken(d), None)),
            (a, b) => Ok((Self::new(a, b).weaken(d), None)),
        }
    }
}
