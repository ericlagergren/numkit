//! Closed real intervals with optional finite endpoints. Infinities denote
//! missing bounds, never elements. This is a subset of decorated interval
//! arithmetic, without a claim of IEEE 1788 conformance.

use crate::{
    ConversionError, DecimalArithmetic, DecimalConvert, Interval, IntervalEndpoint, Rounding,
    Rounding::{Ceiling, Floor},
};

mod absolute;
mod analytic;
mod arithmetic;
#[cfg(feature = "alloc")]
mod backward;
#[cfg(feature = "alloc")]
mod decimal;
mod pown;
mod quotient;
mod real_power;
mod relations;
#[cfg(feature = "alloc")]
mod reverse_square;
mod rounding;

/// Guarantee retained by an interval operation. Combining operands retains
/// at most the weaker guarantee. The ordering goes from weakest to strongest.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum Decoration {
    /// Ill-formed input, also called Not an Interval.
    Ill,
    /// A valid enclosure, possibly empty or computed over a partial domain.
    Trv,
    /// Defined everywhere on the input, possibly discontinuous.
    Def,
    /// Defined and continuous, possibly unbounded.
    Dac,
    /// Defined and continuous with bounded inputs and result.
    Com,
}

/// A decorated closed interval, possibly empty, unbounded or ill-formed.
///
/// Set and order predicates compare the represented sets regardless of
/// decoration. They return false if either operand is ill-formed.
///
/// ```
/// use numkit::{ExtendedInterval as I, Fixed32, Decoration};
/// let n = Fixed32::<0>::from_raw;
/// let x = I::new(Some(n(2)), Some(n(4)));
/// let y = I::new(Some(n(-1)), Some(n(1)));
/// let (left, right) = x.try_div_split(y)?;
/// assert_eq!(left.bounds(), Some((None, Some(n(-2)))));
/// assert_eq!(right.unwrap().bounds(), Some((Some(n(2)), None)));
/// assert_eq!(left.decoration(), Decoration::Trv);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[must_use]
pub struct ExtendedInterval<T> {
    /// Absent for empty and ill-formed inputs. Within a pair, absence
    /// means the corresponding endpoint is unbounded.
    bounds: Option<(Option<T>, Option<T>)>,
    /// Ill is possible only without bounds.
    decoration: Decoration,
}

impl<T: DecimalArithmetic + DecimalConvert> From<Interval<T>> for ExtendedInterval<T> {
    fn from(x: Interval<T>) -> Self {
        let (lo, hi) = x.into_bounds();
        Self::new(Some(lo), Some(hi))
    }
}

impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Use `None` for a missing bound. Reversed bounds and nonfinite
    /// decimal values create an ill-formed interval.
    pub fn new(lo: Option<T>, hi: Option<T>) -> Self {
        if lo.as_ref().is_some_and(|x| !x.is_finite())
            || hi.as_ref().is_some_and(|x| !x.is_finite())
            || matches!((&lo,&hi),(Some(a),Some(b)) if a>b)
        {
            return Self::ill();
        }
        Self {
            decoration: if lo.is_some() && hi.is_some() {
                Decoration::Com
            } else {
                Decoration::Dac
            },
            bounds: Some((lo, hi)),
        }
    }

    /// The empty set.
    pub const fn empty() -> Self {
        Self {
            bounds: None,
            decoration: Decoration::Trv,
        }
    }

    /// An ill-formed interval propagates through all operations.
    pub const fn ill() -> Self {
        Self {
            bounds: None,
            decoration: Decoration::Ill,
        }
    }

    /// Not an Interval (NaI). This is the same invalid datum as [`Self::ill`].
    pub const fn nai() -> Self {
        Self::ill()
    }

    /// Whether this datum is NaI. The empty set is a valid interval.
    pub const fn is_nai(&self) -> bool {
        self.is_ill()
    }

    /// Retain at most the requested guarantee. A stronger request leaves
    /// the input unchanged. Requesting [`Decoration::Ill`] produces NaI.
    pub fn weaken(self, decoration: Decoration) -> Self {
        if decoration == Decoration::Ill {
            Self::nai()
        } else {
            self.capped(decoration)
        }
    }

    /// All real numbers.
    pub const fn entire() -> Self {
        Self {
            bounds: Some((None, None)),
            decoration: Decoration::Dac,
        }
    }

    /// Finite bounds where present, or no pair for empty or ill-formed input.
    pub const fn bounds(self) -> Option<(Option<T>, Option<T>)>
    where
        T: Copy,
    {
        self.bounds
    }

    /// Borrow finite endpoints, keeping unbounded sides distinct from an
    /// absent pair (empty or ill-formed).
    pub fn as_bounds(&self) -> Option<(Option<&T>, Option<&T>)> {
        self.bounds
            .as_ref()
            .map(|(lo, hi)| (lo.as_ref(), hi.as_ref()))
    }

    /// Take the two optional endpoints without cloning.
    pub fn into_bounds(self) -> Option<(Option<T>, Option<T>)> {
        self.bounds
    }
    /// Current domain guarantee.
    pub const fn decoration(&self) -> Decoration {
        self.decoration
    }
    /// Whether this is a valid empty set.
    pub const fn is_empty(&self) -> bool {
        self.bounds.is_none() && !self.is_ill()
    }
    /// Whether input validation failed.
    pub const fn is_ill(&self) -> bool {
        matches!(self.decoration, Decoration::Ill)
    }

    /// Membership in a closed set. Neither infinities nor NaNs are members.
    pub fn contains(&self, x: T) -> bool {
        x.is_finite()
            && self
                .as_bounds()
                .is_some_and(|(lo, hi)| lo.is_none_or(|a| a <= &x) && hi.is_none_or(|b| b >= &x))
    }

    /// Carry the weakest guarantee through a computation.
    fn capped(mut self, d: Decoration) -> Self {
        self.decoration = self.decoration.min(d);
        self
    }

    /// Coalesce touching or overlapping quotient components after rounding.
    fn join_quotient(left: Self, right: Self) -> (Self, Option<Self>) {
        if right.bounds.is_none() {
            return (left, None);
        }
        if let (Some((_, Some(u))), Some((Some(v), _))) = (left.as_bounds(), right.as_bounds())
            && u < v
        {
            return (left, Some(right));
        }
        (left.hull(right), None)
    }

    /// Smallest closed interval containing both operands.
    pub fn hull(self, other: Self) -> Self {
        if self.is_ill() || other.is_ill() {
            return Self::ill();
        }
        let d = self.decoration.min(other.decoration);
        match (self.bounds, other.bounds) {
            (None, bounds) | (bounds, None) => Self {
                bounds,
                decoration: d,
            },
            (Some((a, b)), Some((c, e))) => Self::new(
                a.zip(c).map(|(x, y)| if x < y { x } else { y }),
                b.zip(e).map(|(x, y)| if x > y { x } else { y }),
            )
            .capped(d),
        }
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Enclose the square roots of the nonnegative part. A strictly
    /// negative interval gives the empty set.
    ///
    /// # Errors
    ///
    /// Returns an error if a finite endpoint cannot be represented.
    pub fn try_sqrt(self) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        if hi.is_some_and(|x| x < T::ORIGIN) {
            return Ok(Self::empty());
        }
        let (lower, d) = match lo {
            Some(x) if x >= T::ORIGIN => (x.root_bound(Floor)?, self.decoration),
            _ => (T::ORIGIN, Decoration::Trv),
        };
        Ok(Self::new(Some(lower), hi.map(|x| x.root_bound(Ceiling)).transpose()?).capped(d))
    }

    /// Divide over the nonzero part of the divisor. Return the closed
    /// components in ascending order, merging overlapping rounded bounds.
    /// A zero-only divisor gives one empty interval. A divisor containing
    /// zero limits the decoration to [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Finite quotient bounds must fit the endpoint format.
    pub fn try_div_split(self, divisor: Self) -> Result<(Self, Option<Self>), ConversionError> {
        let (left, right) = self.quotient_pair(divisor)?;
        Ok(Self::join_quotient(left, right))
    }

    /// Hull of [`Self::try_div_split`], including any gap between components.
    ///
    /// # Errors
    ///
    /// Finite quotient bounds must fit the endpoint format.
    pub fn try_div(self, divisor: Self) -> Result<Self, ConversionError> {
        let (a, b) = self.try_div_split(divisor)?;
        Ok(b.map_or(a, |x| a.hull(x)))
    }
}
