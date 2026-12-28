//! Order and set relations with the IEEE 1788 rules for empty and
//! unbounded sets.

use super::{DecimalArithmetic, DecimalConvert, ExtendedInterval};
use crate::interval::{max, min};

/// Every relation is false if either operand is ill-formed. Otherwise the
/// result follows from the quantifiers over the elements, which decides
/// the cases with an empty operand:
///
/// | Relation | Both empty | Only `self` empty | Only `other` empty |
/// | --- | --- | --- | --- |
/// | `is_subset`, `is_interior` | true | true | false |
/// | `is_disjoint`, `precedes`, `strictly_precedes` | true | true | true |
/// | `is_less`, `is_strictly_less` | true | false | false |
///
/// Decorations otherwise have no effect.
///
/// ```
/// use numkit::{ExtendedInterval as I, Fixed32};
/// let n = Fixed32::<0>::from_raw;
/// let ray = I::new(Some(n(2)), None);
/// let all = I::entire();
/// assert!(ray.is_interior(all) && all.is_interior(all));
/// assert!(I::new(None, Some(n(2))).precedes(ray));
/// assert!(I::empty().is_subset(ray) && !I::ill().is_subset(ray));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Compare nonempty sets, or return the entry for empty operands.
    fn relate(
        self,
        other: Self,
        (both, left, right): (bool, bool, bool),
        f: impl FnOnce((Option<T>, Option<T>), (Option<T>, Option<T>)) -> bool,
    ) -> bool {
        if self.is_ill() || other.is_ill() {
            return false;
        }
        match (self.bounds, other.bounds) {
            (Some(x), Some(y)) => f(x, y),
            (None, None) => both,
            (None, _) => left,
            (_, None) => right,
        }
    }

    /// Alias for [`Self::is_subset`].
    pub fn subset(self, other: Self) -> bool {
        self.is_subset(other)
    }

    /// Alias for [`Self::is_interior`].
    pub fn interior(self, other: Self) -> bool {
        self.is_interior(other)
    }

    /// Alias for [`Self::is_disjoint`].
    pub fn disjoint(self, other: Self) -> bool {
        self.is_disjoint(other)
    }

    /// Alias for [`Self::is_less`].
    pub fn less(self, other: Self) -> bool {
        self.is_less(other)
    }

    /// Whether every element also belongs to the other set.
    pub fn is_subset(self, other: Self) -> bool {
        self.relate(other, (true, true, false), |(a, b), (c, d)| {
            c.is_none_or(|c| a.is_some_and(|a| c <= a))
                && d.is_none_or(|d| b.is_some_and(|b| b <= d))
        })
    }

    /// Whether this set lies in the topological interior of the other one.
    /// A missing bound of `other` is no boundary, so all real numbers are
    /// interior to themselves.
    pub fn is_interior(self, other: Self) -> bool {
        self.relate(other, (true, true, false), |(a, b), (c, d)| {
            c.is_none_or(|c| a.is_some_and(|a| c < a)) && d.is_none_or(|d| b.is_some_and(|b| b < d))
        })
    }

    /// Whether the sets share no element.
    pub fn is_disjoint(self, other: Self) -> bool {
        self.relate(other, (true, true, true), |(a, b), (c, d)| {
            b.zip(c).is_some_and(|(b, c)| b < c) || d.zip(a).is_some_and(|(d, a)| d < a)
        })
    }

    /// Whether every element has a counterpart at least as large in the
    /// other set, and every element there one at most as large here.
    /// This compares the bounds in pairs, so the sets can overlap.
    pub fn is_less(self, other: Self) -> bool {
        self.relate(other, (true, false, false), |(a, b), (c, d)| {
            a.is_none_or(|a| c.is_some_and(|c| a <= c))
                && d.is_none_or(|d| b.is_some_and(|b| b <= d))
        })
    }

    /// [`Self::is_less`] with counterparts that are strictly larger and
    /// strictly smaller. Two bounds missing on the same side satisfy it.
    pub fn is_strictly_less(self, other: Self) -> bool {
        self.relate(other, (true, false, false), |(a, b), (c, d)| {
            a.is_none_or(|a| c.is_some_and(|c| a < c)) && d.is_none_or(|d| b.is_some_and(|b| b < d))
        })
    }

    /// Whether no element here exceeds any element of the other set.
    pub fn precedes(self, other: Self) -> bool {
        self.relate(other, (true, true, true), |(_, b), (c, _)| {
            b.zip(c).is_some_and(|(b, c)| b <= c)
        })
    }

    /// Whether every element here is below every element of the other set.
    pub fn strictly_precedes(self, other: Self) -> bool {
        self.relate(other, (true, true, true), |(_, b), (c, _)| {
            b.zip(c).is_some_and(|(b, c)| b < c)
        })
    }

    /// Range of the lesser of two independent values, one from each set.
    /// The result is exact. An ill-formed operand takes precedence over
    /// an empty one.
    ///
    /// ```
    /// use numkit::{Bid64, Decoration, ExtendedInterval};
    /// let left = ExtendedInterval::new(None, Some(Bid64::ONE));
    /// let right = ExtendedInterval::new(Some(Bid64::ZERO), None);
    /// let lesser = left.min(right);
    /// assert_eq!(lesser, left);
    /// assert_eq!(lesser.decoration(), Decoration::Dac);
    /// assert_eq!(left.max(right), right);
    /// ```
    pub fn min(self, other: Self) -> Self {
        self.extrema(other, false)
    }

    /// Range of the greater of two independent values, one from each set.
    /// The result is exact. An ill-formed operand takes precedence over
    /// an empty one.
    pub fn max(self, other: Self) -> Self {
        self.extrema(other, true)
    }

    /// Both pointwise operations are increasing in each operand. A missing
    /// endpoint wins for the lower minimum or upper maximum only.
    fn extrema(self, other: Self, maximum: bool) -> Self {
        if self.is_ill() || other.is_ill() {
            return Self::ill();
        }
        let (Some((a, b)), Some((c, d))) = (self.bounds, other.bounds) else {
            return Self::empty();
        };
        let edge = |x: Option<T>, y: Option<T>, lower| match (x, y) {
            (Some(x), Some(y)) => Some(if maximum { max(x, y) } else { min(x, y) }),
            (x, y) if maximum == lower => x.or(y),
            _ => None,
        };
        Self::new(edge(a, c, true), edge(b, d, false)).capped(self.decoration.min(other.decoration))
    }
}
