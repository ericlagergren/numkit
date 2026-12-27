//! Closed real intervals with optional finite endpoints. Infinities denote
//! missing bounds, never elements. This is a subset of decorated interval
//! arithmetic, without a claim of IEEE 1788 conformance.

use crate::{
    ConversionError, Interval, IntervalEndpoint, Rounding,
    Rounding::{Ceiling, Floor},
};

mod arithmetic;
mod relations;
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

impl<T: IntervalEndpoint> From<Interval<T>> for ExtendedInterval<T> {
    fn from(x: Interval<T>) -> Self {
        Self::new(Some(x.lower()), Some(x.upper()))
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Use `None` for a missing bound. Reversed bounds and nonfinite
    /// decimal values create an ill-formed interval.
    pub fn new(lo: Option<T>, hi: Option<T>) -> Self {
        if lo.is_some_and(|x| !x.is_finite())
            || hi.is_some_and(|x| !x.is_finite())
            || matches!((lo,hi),(Some(a),Some(b)) if a>b)
        {
            return Self::ill();
        }
        Self {
            bounds: Some((lo, hi)),
            decoration: if lo.is_some() && hi.is_some() {
                Decoration::Com
            } else {
                Decoration::Dac
            },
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
    pub const fn is_nai(self) -> bool {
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
    pub const fn bounds(self) -> Option<(Option<T>, Option<T>)> {
        self.bounds
    }
    /// Current domain guarantee.
    pub const fn decoration(self) -> Decoration {
        self.decoration
    }
    /// Whether this is a valid empty set.
    pub const fn is_empty(self) -> bool {
        self.bounds.is_none() && !self.is_ill()
    }
    /// Whether input validation failed.
    pub const fn is_ill(self) -> bool {
        matches!(self.decoration, Decoration::Ill)
    }

    /// Membership in a closed set. Neither infinities nor NaNs are members.
    pub fn contains(self, x: T) -> bool {
        x.is_finite()
            && self
                .bounds
                .is_some_and(|(lo, hi)| lo.is_none_or(|a| a <= x) && hi.is_none_or(|b| b >= x))
    }

    /// Carry the weakest guarantee through a computation.
    fn capped(mut self, d: Decoration) -> Self {
        self.decoration = self.decoration.min(d);
        self
    }

    /// Smallest closed interval containing both operands.
    pub fn hull(self, other: Self) -> Self {
        if self.is_ill() || other.is_ill() {
            return Self::ill();
        }
        let d = self.decoration.min(other.decoration);
        match (self.bounds, other.bounds) {
            (None, _) => other.capped(d),
            (_, None) => self.capped(d),
            (Some((a, b)), Some((c, e))) => Self::new(
                a.zip(c).map(|(x, y)| if x < y { x } else { y }),
                b.zip(e).map(|(x, y)| if x > y { x } else { y }),
            )
            .capped(d),
        }
    }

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
        if self.is_ill() || divisor.is_ill() {
            return Ok((Self::ill(), None));
        }
        let (Some((lo, hi)), Some((a, b))) = (self.bounds, divisor.bounds) else {
            return Ok((Self::empty(), None));
        };
        let z = T::ORIGIN;
        let d = if divisor.contains(z) {
            Decoration::Trv
        } else {
            self.decoration.min(divisor.decoration)
        };
        // On a negative denominator branch the quotient decreases in
        // the numerator. For either branch, the endpoint farthest from
        // zero minimizes the magnitude, including a limit of zero at infinity.
        let branch = |negative: bool, near: T, far: Option<T>| -> Result<Self, ConversionError> {
            let endpoint = |lower: bool| -> Result<Option<T>, ConversionError> {
                let Some(x) = (if lower != negative { lo } else { hi }) else {
                    return Ok(None);
                };
                if x.is_zero() {
                    return Ok(Some(z));
                }
                let away = lower == (x.is_sign_negative() != negative);
                let y = if away {
                    if near.is_zero() {
                        return Ok(None);
                    }
                    near
                } else if let Some(f) = far {
                    f
                } else {
                    return Ok(Some(z));
                };
                x.quotient_bound(y, if lower { Floor } else { Ceiling })
                    .map(Some)
            };
            Ok(Self::new(endpoint(true)?, endpoint(false)?).capped(d))
        };
        let mut first = None;
        if a.is_none_or(|x| x < z) {
            first = Some(branch(true, b.filter(|x| *x < z).unwrap_or(z), a)?);
        }
        if b.is_none_or(|x| x > z) {
            let right = branch(false, a.filter(|x| *x > z).unwrap_or(z), b)?;
            if let Some(left) = first {
                let (l, r) = if hi.is_some_and(|x| x < z) {
                    (right, left)
                } else {
                    (left, right)
                };
                if let (Some((_, Some(u))), Some((Some(v), _))) = (l.bounds, r.bounds)
                    && u < v
                {
                    return Ok((l, Some(r)));
                }
                return Ok((l.hull(r), None));
            }
            first = Some(right);
        }
        Ok((first.unwrap_or_else(Self::empty), None))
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
