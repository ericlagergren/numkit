//! Arithmetic on sets with missing bounds. Select the endpoints that give
//! each bound from the signs first, so only a bound that must be finite
//! can overflow.

use super::{
    Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, Interval, IntervalEndpoint,
    Rounding,
};
use crate::{
    DecimalMean,
    interval::{max, min, reciprocal},
};

/// Lower and upper bounds, absent where the set is unbounded.
type Bounds<T> = (Option<T>, Option<T>);

/// Bound a sum or a difference. A missing term leaves it unbounded.
fn sum<T: IntervalEndpoint>(
    x: Option<T>,
    y: Option<T>,
    sub: bool,
    r: Rounding,
) -> Result<Option<T>, ConversionError> {
    let (Some(x), Some(y)) = (x, y) else {
        return Ok(None);
    };
    x.sum_bound(y, sub, r).map(Some)
}

/// Bound the product of two endpoints plus an optional addend. Infinities
/// are limits and not elements, so zero times a missing bound is zero.
fn product<T: IntervalEndpoint>(
    x: Option<T>,
    y: Option<T>,
    c: Option<T>,
    r: Rounding,
) -> Result<Option<T>, ConversionError> {
    match (x, y) {
        (Some(x), Some(y)) => x.product_bound(y, c, r).map(Some),
        (Some(z), None) | (None, Some(z)) if z.is_zero() => Ok(Some(c.unwrap_or(T::ORIGIN))),
        _ => Ok(None),
    }
}

/// Lower bound of x * y + c, or the upper bound when rounding up.
///
/// The upper bound for y is minus the lower bound for −y. Name the bounds
/// of y so that both cases share one table, where `near` takes the place
/// of the lower bound and `far` that of the upper bound.
pub(super) fn product_extremum<T: Copy + PartialOrd, U: crate::DecimalArithmetic>(
    (a, b): Bounds<T>,
    y: Bounds<T>,
    zero: T,
    r: Rounding,
    mut evaluate: impl FnMut(Option<T>, Option<T>) -> Result<Option<U>, ConversionError>,
) -> Result<Option<U>, ConversionError> {
    let nonnegative = |x: Option<T>| x.is_some_and(|x| x >= zero);
    let nonpositive = |x: Option<T>| x.is_some_and(|x| x <= zero);
    let ((near, far), above, below) = if r == Floor {
        (y, nonnegative(y.0), nonpositive(y.1))
    } else {
        ((y.1, y.0), nonpositive(y.1), nonnegative(y.0))
    };
    let (x, y) = match (nonnegative(a), nonpositive(b)) {
        (true, _) => (if above { a } else { b }, near),
        (_, true) => (if below { b } else { a }, far),
        _ if above => (a, far),
        _ if below => (b, near),
        _ => {
            // Both sets have elements on either side of zero. Each of the
            // two candidates has the sign of the bound, so an overflow in
            // one overflows the bound, unless the other is unbounded.
            if a.is_none() || b.is_none() || near.is_none() || far.is_none() {
                return Ok(None);
            }
            let (p, q) = (evaluate(a, far)?, evaluate(b, near)?);
            return Ok(p
                .zip(q)
                .map(|(p, q)| if r == Floor { min(p, q) } else { max(p, q) }));
        }
    };
    evaluate(x, y)
}

/// Evaluate a selected product endpoint on the bounded format's grid.
fn extremum<T: IntervalEndpoint>(
    x: Bounds<T>,
    y: Bounds<T>,
    c: Option<T>,
    r: Rounding,
) -> Result<Option<T>, ConversionError> {
    product_extremum(x, y, T::ORIGIN, r, |a, b| product(a, b, c, r))
}

/// Finite bounds must fit the endpoint format. An unbounded side stays
/// unbounded and never takes the place of a bound that overflowed.
///
/// The operations accept the empty set and ill-formed intervals. One
/// ill-formed operand gives an ill-formed result, and otherwise one empty
/// operand gives the empty set.
///
/// ```
/// use numkit::{Decoration, ExtendedInterval as I, Fixed32};
/// let n = Fixed32::<0>::from_raw;
/// let ray = I::new(Some(n(2)), None);
/// let zero = I::new(Some(n(0)), Some(n(0)));
/// assert_eq!(ray.try_mul(zero)?.bounds(), zero.bounds());
/// assert_eq!(ray.try_sub(ray)?, I::entire());
/// assert_eq!(ray.try_recip()?.bounds(), Some((Some(n(0)), Some(n(1)))));
/// assert_eq!(ray.try_recip()?.decoration(), Decoration::Dac);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Apply an operation defined on all real arguments.
    fn binary(
        self,
        b: Self,
        f: impl FnOnce(Bounds<T>, Bounds<T>) -> Result<Bounds<T>, ConversionError>,
    ) -> Result<Self, ConversionError> {
        if self.is_ill() || b.is_ill() {
            return Ok(Self::ill());
        }
        let (Some(x), Some(y)) = (self.bounds, b.bounds) else {
            return Ok(Self::empty());
        };
        let (lo, hi) = f(x, y)?;
        Ok(Self::new(lo, hi).capped(self.decoration.min(b.decoration)))
    }

    /// Reflect about zero.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable negation.
    pub fn try_neg(self) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        let negate = |x: Option<T>| x.map(|x| x.try_neg()).transpose();
        Ok(Self::new(negate(hi)?, negate(lo)?).capped(self.decoration))
    }

    /// Enclose the sum.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_add(self, b: Self) -> Result<Self, ConversionError> {
        self.binary(b, |(a, b), (c, d)| {
            Ok((sum(a, c, false, Floor)?, sum(b, d, false, Ceiling)?))
        })
    }

    /// Enclose the difference of two independent values.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_sub(self, b: Self) -> Result<Self, ConversionError> {
        self.binary(b, |(a, b), (c, d)| {
            Ok((sum(a, d, true, Floor)?, sum(b, c, true, Ceiling)?))
        })
    }

    /// Enclose products of two independent values. The product of `{0}`
    /// and any nonempty set is `{0}`.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_mul(self, b: Self) -> Result<Self, ConversionError> {
        self.binary(b, |x, y| {
            Ok((extremum(x, y, None, Floor)?, extremum(x, y, None, Ceiling)?))
        })
    }

    /// Enclose `self * b + c` without rounding the intermediate product.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit. The product alone need not.
    pub fn try_mul_add(self, b: Self, c: Self) -> Result<Self, ConversionError> {
        if self.is_ill() || b.is_ill() || c.is_ill() {
            return Ok(Self::ill());
        }
        let Some((lo, hi)) = c.bounds else {
            return Ok(Self::empty());
        };
        let bound = |x, y, c: Option<T>, r| match c {
            Some(_) => extremum(x, y, c, r),
            None => Ok(None),
        };
        self.binary(b, |x, y| {
            Ok((bound(x, y, lo, Floor)?, bound(x, y, hi, Ceiling)?))
        })
        .map(|x| x.capped(c.decoration))
    }

    /// Enclose the square of one variable, respecting its dependence on itself.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_square(self) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        // The endpoint nearer to zero, or none if zero is an element.
        let near = lo
            .filter(|x| *x > T::ORIGIN)
            .or_else(|| hi.filter(|x| *x < T::ORIGIN));
        let lower = match near {
            Some(x) => x.product_bound(x, None, Floor)?,
            None => T::ORIGIN,
        };
        let upper = match (lo, hi) {
            (Some(a), Some(b)) => {
                let far = if a.total_cmp_abs(&b).is_gt() { a } else { b };
                Some(far.product_bound(far, None, Ceiling)?)
            }
            _ => None,
        };
        Ok(Self::new(Some(lower), upper).capped(self.decoration))
    }

    /// Enclose the reciprocals of the nonzero part. If zero lies inside,
    /// return all real numbers, the hull of two rays. `{0}` alone gives the
    /// empty set. An input containing zero limits the decoration to
    /// [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_recip(self) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        let z = T::ORIGIN;
        let (below, above) = (lo.is_none_or(|x| x < z), hi.is_none_or(|x| x > z));
        if !below && !above {
            return Ok(Self::empty());
        }
        // On one side of zero the reciprocal decreases. It tends to zero
        // at a missing bound and is unbounded next to zero.
        let bound = |x: Option<T>, r| match x {
            None => Ok(Some(z)),
            Some(x) if x.is_zero() => Ok(None),
            Some(x) => reciprocal(x, r).map(Some),
        };
        let y = if below && above {
            Self::entire()
        } else {
            Self::new(bound(hi, Floor)?, bound(lo, Ceiling)?)
        };
        Ok(y.capped(if self.contains(z) {
            Decoration::Trv
        } else {
            self.decoration
        }))
    }
}

impl<T: crate::DecimalArithmetic + crate::DecimalConvert> ExtendedInterval<T> {
    /// Values common to both operands. Disjoint operands give the empty set.
    ///
    /// The decoration is the weaker one of the operands, as for
    /// [`Self::hull`]. IEEE 1788 instead always assigns
    /// [`Decoration::Trv`] to both operations.
    pub fn intersection(self, other: Self) -> Self {
        if self.is_ill() || other.is_ill() {
            return Self::ill();
        }
        let (Some((a, b)), Some((c, d))) = (self.bounds, other.bounds) else {
            return Self::empty();
        };
        let lo = match (a, c) {
            (Some(x), Some(y)) => Some(max(x, y)),
            (x, y) => x.or(y),
        };
        let hi = match (b, d) {
            (Some(x), Some(y)) => Some(min(x, y)),
            (x, y) => x.or(y),
        };
        if lo.as_ref().zip(hi.as_ref()).is_some_and(|(x, y)| x > y) {
            return Self::empty();
        }
        Self::new(lo, hi).capped(self.decoration.min(other.decoration))
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Enclosure of the set `z` with `z + b` equal to `self`, or all real
    /// numbers if none exists. See
    /// [`Interval::try_cancel_sub`].
    ///
    /// An empty `self` gives the empty set if `b` is empty or bounded.
    /// Any other empty or unbounded operand, or a `b` wider than `self`,
    /// gives all real numbers. The decoration is always
    /// [`Decoration::Trv`] for valid operands.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_cancel_sub(self, b: Self) -> Result<Self, ConversionError>
    where
        T: DecimalMean,
    {
        self.cancel(b, Interval::cancel_sub)
    }

    /// Enclosure of the set `z` with `z - b` equal to `self`. This is
    /// [`Self::try_cancel_sub`] with the negation of `b`.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit.
    pub fn try_cancel_add(self, b: Self) -> Result<Self, ConversionError>
    where
        T: DecimalMean,
    {
        self.cancel(b, Interval::cancel_add)
    }

    /// Reduce to bounded operands. `None` stands for a wider `b`.
    fn cancel(
        self,
        b: Self,
        f: impl FnOnce(Interval<T>, Interval<T>) -> Result<Option<Interval<T>>, ConversionError>,
    ) -> Result<Self, ConversionError> {
        if self.is_ill() || b.is_ill() {
            return Ok(Self::ill());
        }
        let bounded = |x: Self| match x.bounds {
            Some((Some(lo), Some(hi))) => Interval::new(lo, hi).ok(),
            _ => None,
        };
        let z = match (bounded(self), bounded(b)) {
            (Some(x), Some(y)) => f(x, y)?.map_or_else(Self::entire, Self::from),
            (None, y) if self.is_empty() && (y.is_some() || b.is_empty()) => Self::empty(),
            _ => Self::entire(),
        };
        Ok(z.capped(Decoration::Trv))
    }
}
