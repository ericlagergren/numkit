//! Relative positions of two intervals in the order used by IEEE 1788.

use super::{DecimalArithmetic, DecimalConvert, Interval};
use crate::ExtendedInterval;

/// The IEEE 1788 overlap state of a first interval X relative to a second Y.
///
/// Bounds compare numerically. A missing left endpoint is below every
/// finite endpoint and a missing right endpoint is above every finite
/// endpoint. Equal bounds on the same side take precedence over a shared
/// point, so a singleton at the left endpoint of a wider interval starts it.
///
/// See [`Interval::overlap`] and [`ExtendedInterval::overlap`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Overlap {
    /// Both intervals are empty.
    BothEmpty,
    /// Only X is empty.
    FirstEmpty,
    /// Only Y is empty.
    SecondEmpty,
    /// X ends strictly before Y starts.
    Before,
    /// X and Y have positive width and the upper bound of X is the lower bound of Y.
    Meets,
    /// X starts first, the interiors intersect and Y ends last.
    Overlaps,
    /// The lower bounds agree and X ends first.
    Starts,
    /// Both bounds of X are strictly between the bounds of Y.
    ContainedBy,
    /// The upper bounds agree and Y starts first.
    Finishes,
    /// Both nonempty intervals have equal bounds.
    Equals,
    /// The upper bounds agree and X starts first.
    FinishedBy,
    /// Both bounds of Y are strictly between the bounds of X.
    Contains,
    /// The lower bounds agree and Y ends first.
    StartedBy,
    /// Y starts first, the interiors intersect and X ends last.
    OverlappedBy,
    /// X and Y have positive width and the lower bound of X is the upper bound of Y.
    MetBy,
    /// X starts strictly after Y ends.
    After,
}

impl Overlap {
    /// Exchange the first and second interval.
    #[must_use]
    pub const fn reverse(self) -> Self {
        match self {
            Self::BothEmpty | Self::Equals => self,
            Self::FirstEmpty => Self::SecondEmpty,
            Self::SecondEmpty => Self::FirstEmpty,
            Self::Before => Self::After,
            Self::Meets => Self::MetBy,
            Self::Overlaps => Self::OverlappedBy,
            Self::Starts => Self::StartedBy,
            Self::ContainedBy => Self::Contains,
            Self::Finishes => Self::FinishedBy,
            Self::FinishedBy => Self::Finishes,
            Self::Contains => Self::ContainedBy,
            Self::StartedBy => Self::Starts,
            Self::OverlappedBy => Self::Overlaps,
            Self::MetBy => Self::Meets,
            Self::After => Self::Before,
        }
    }
}

/// A missing upper bound represents positive infinity.
fn ends_later<T: PartialOrd>(a: Option<&T>, b: Option<&T>) -> bool {
    match (a, b) {
        (None, Some(_)) => true,
        (Some(a), Some(b)) => a > b,
        _ => false,
    }
}

/// The first interval begins strictly earlier. If it also ends earlier
/// then b and c are both finite, so their relative order suffices.
fn earlier<T: PartialOrd>(b: Option<&T>, c: Option<&T>, d: Option<&T>) -> Overlap {
    if b == d {
        Overlap::FinishedBy
    } else if ends_later(b, d) {
        Overlap::Contains
    } else if b < c {
        Overlap::Before
    } else if b == c {
        Overlap::Meets
    } else {
        Overlap::Overlaps
    }
}

/// The order on optional lower bounds already treats a missing value
/// as negative infinity. All present bounds have passed validation.
fn classify<T: PartialOrd>(
    (a, b): (Option<&T>, Option<&T>),
    (c, d): (Option<&T>, Option<&T>),
) -> Overlap {
    if a < c {
        earlier(b, c, d)
    } else if a > c {
        earlier(d, a, b).reverse()
    } else if b == d {
        Overlap::Equals
    } else if ends_later(b, d) {
        Overlap::StartedBy
    } else {
        Overlap::Starts
    }
}

impl<T: DecimalArithmetic + DecimalConvert> Interval<T> {
    /// Classify the relative positions of two nonempty closed intervals.
    /// Endpoint quantum and zero signs have no effect.
    ///
    /// ```
    /// use numkit::{Fixed32, Interval, Overlap};
    /// let n = Fixed32::<0>::from_raw;
    /// let a = Interval::new(n(1), n(3))?;
    /// let b = Interval::new(n(3), n(5))?;
    /// assert_eq!(a.overlap(&b), Overlap::Meets);
    /// assert_eq!(b.overlap(&a), a.overlap(&b).reverse());
    /// assert_eq!(Interval::singleton(n(3))?.overlap(&b), Overlap::Starts);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn overlap(&self, other: &Self) -> Overlap {
        classify(
            (Some(&self.lo), Some(&self.hi)),
            (Some(&other.lo), Some(&other.hi)),
        )
    }
}

impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Classify two sets, including empty sets and unbounded rays.
    /// NaI in either position gives `None`. All other decorations are ignored.
    ///
    /// ```
    /// use numkit::{ExtendedInterval as I, Fixed32, Overlap};
    /// let ray = I::new(Some(Fixed32::<0>::from_raw(3)), None);
    /// assert_eq!(ray.overlap(&I::entire()), Some(Overlap::Finishes));
    /// assert_eq!(ray.overlap(&I::empty()), Some(Overlap::SecondEmpty));
    /// assert_eq!(ray.overlap(&I::nai()), None);
    /// ```
    pub fn overlap(&self, other: &Self) -> Option<Overlap> {
        if self.is_nai() || other.is_nai() {
            return None;
        }
        Some(match (self.as_bounds(), other.as_bounds()) {
            (None, None) => Overlap::BothEmpty,
            (None, Some(_)) => Overlap::FirstEmpty,
            (Some(_), None) => Overlap::SecondEmpty,
            (Some(x), Some(y)) => classify(x, y),
        })
    }
}
