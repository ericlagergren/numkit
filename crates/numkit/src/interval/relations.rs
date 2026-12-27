//! Order and set relations between nonempty bounded intervals.

use super::{DecimalArithmetic, DecimalConvert, Interval, max, min};

/// Each relation compares sets of real numbers, so both signs of zero are
/// equal and the quantum has no effect. The pairs of names follow IEEE 1788.
///
/// ```
/// use numkit::{Fixed64, Interval};
/// let n = Fixed64::<0>::from_raw;
/// let x = Interval::new(n(1), n(3))?;
/// let y = Interval::new(n(3), n(5))?;
/// assert!(x.precedes(&y) && !x.strictly_precedes(&y));
/// assert!(x.is_strictly_less(&y) && !x.is_disjoint(&y));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
impl<T: DecimalArithmetic + DecimalConvert> Interval<T> {
    /// Whether every value also belongs to the other interval.
    pub fn is_subset(&self, other: &Self) -> bool {
        other.lo <= self.lo && self.hi <= other.hi
    }

    /// Whether this interval lies in the topological interior of the
    /// other one, touching neither endpoint.
    pub fn is_interior(&self, other: &Self) -> bool {
        other.lo < self.lo && self.hi < other.hi
    }

    /// Whether the intervals share no value.
    pub fn is_disjoint(&self, other: &Self) -> bool {
        self.hi < other.lo || other.hi < self.lo
    }

    /// Whether every value here has a counterpart at least as large in the
    /// other interval, and every value there one at most as large here.
    /// This compares the endpoints in pairs, so the intervals can overlap.
    pub fn is_less(&self, other: &Self) -> bool {
        self.lo <= other.lo && self.hi <= other.hi
    }

    /// [`Self::is_less`] with strict comparisons of both endpoint pairs.
    pub fn is_strictly_less(&self, other: &Self) -> bool {
        self.lo < other.lo && self.hi < other.hi
    }

    /// Whether no value here exceeds any value of the other interval.
    /// The intervals can share an endpoint.
    pub fn precedes(&self, other: &Self) -> bool {
        self.hi <= other.lo
    }

    /// Whether every value here is below every value of the other interval.
    pub fn strictly_precedes(&self, other: &Self) -> bool {
        self.hi < other.lo
    }

    /// Range of the lesser of two independent values, one from each interval.
    /// The bounds are exact.
    pub fn min(self, other: Self) -> Self {
        Self {
            lo: min(self.lo, other.lo),
            hi: min(self.hi, other.hi),
        }
    }

    /// Range of the greater of two independent values, one from each interval.
    /// The bounds are exact.
    pub fn max(self, other: Self) -> Self {
        Self {
            lo: max(self.lo, other.lo),
            hi: max(self.hi, other.hi),
        }
    }
}
