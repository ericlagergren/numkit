//! Real preimages of the hyperbolic cosine, clipped before rounding.

use core::cmp::Ordering;

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Rounding, acosh, directed};
use crate::{Decoration, ExtendedInterval, Status};

/// Domain, target or returned enclosure.
type Set = ExtendedInterval<Decimal>;

/// An inconclusive comparison cannot certify an empty set.
const fn unresolved(cx: &mut Context) -> ConversionError {
    cx.raise(Status::INSUFFICIENT_STORAGE);
    ConversionError::Range
}

/// Compare |x| with acosh(t) for t ≥ 1. Only strict separation
/// certifies a nontrivial comparison. Equality with a rounded bound
/// does not justify discarding a component.
fn compare(x: &Decimal, t: &Decimal, cx: &mut Context) -> Result<Ordering, ConversionError> {
    if *t == Decimal::ONE {
        return Ok(if x.is_zero() {
            Ordering::Equal
        } else {
            Ordering::Greater
        });
    }
    if x.is_zero() {
        return Ok(Ordering::Less);
    }
    let x = x.abs();
    let mut p = 16usize;
    loop {
        if !crate::coeff::fits(p as u64) {
            return Err(unresolved(cx));
        }
        let mut work = Context::new(p).map_err(|_| unresolved(cx))?;
        let mut bound =
            |mode| directed(&mut work, mode, |c| acosh(t, c)).map_err(|_| unresolved(cx));
        if x < bound(Floor)? {
            return Ok(Ordering::Less);
        }
        if x > bound(Ceiling)? {
            return Ok(Ordering::Greater);
        }
        if p == Context::MAX_PRECISION {
            return Err(unresolved(cx));
        }
        p = p.checked_mul(2).map_or(Context::MAX_PRECISION, |next| {
            next.min(Context::MAX_PRECISION)
        });
    }
}

/// An unrounded finite boundary.
enum Edge<'a> {
    /// Exact, signed domain boundary.
    Given(&'a Decimal),
    /// Inverse hyperbolic cosine, optionally reflected.
    Inverse(&'a Decimal, bool),
}

impl Edge<'_> {
    /// Reflect both rounding and sign on a negative branch.
    fn round(self, mode: Rounding, cx: &mut Context) -> Result<Decimal, ConversionError> {
        match self {
            Self::Given(x) => directed(cx, mode, |c| c.round(x)),
            Self::Inverse(t, negative) => {
                let mode = if negative {
                    super::opposite(mode)
                } else {
                    mode
                };
                let a = directed(cx, mode, |c| acosh(t, c))?;
                Ok(if negative { -a } else { a })
            }
        }
    }
}

/// One nonempty component. A missing edge is an unbounded side.
struct Part<'a> {
    /// Left edge.
    lo: Option<Edge<'a>>,
    /// Right edge.
    hi: Option<Edge<'a>>,
}

impl<'a> Part<'a> {
    /// Work in magnitudes on one side of the origin. On the negative
    /// side the domain's upper bound is the one nearest zero. Restore
    /// signed order after deciding both intersections.
    fn clip(
        lower: &'a Decimal,
        upper: Option<&'a Decimal>,
        domain: (Option<&'a Decimal>, Option<&'a Decimal>),
        negative: bool,
        cx: &mut Context,
    ) -> Result<Option<Self>, ConversionError> {
        let (near, far) = if negative {
            (domain.1, domain.0)
        } else {
            domain
        };
        let same_side = |x: &Decimal| x.is_zero() || x.is_sign_negative() == negative;
        if far.is_some_and(|x| !same_side(x)) {
            return Ok(None);
        }
        let near = near.filter(|x| same_side(x));
        if let (Some(x), Some(t)) = (near, upper)
            && compare(x, t, cx)?.is_gt()
        {
            return Ok(None);
        }
        if let Some(x) = far
            && compare(x, lower, cx)?.is_lt()
        {
            return Ok(None);
        }
        let inner = match near {
            Some(x) if !compare(x, lower, cx)?.is_lt() => Edge::Given(x),
            _ => Edge::Inverse(lower, negative),
        };
        let outer = match (far, upper) {
            (Some(x), Some(t)) if compare(x, t, cx)?.is_gt() => Some(Edge::Inverse(t, negative)),
            (Some(x), _) => Some(Edge::Given(x)),
            (None, t) => t.map(|t| Edge::Inverse(t, negative)),
        };
        let (lo, hi) = if negative {
            (outer, Some(inner))
        } else {
            (Some(inner), outer)
        };
        Ok(Some(Self { lo, hi }))
    }

    /// Round the retained component after completing all comparisons.
    fn enclose(self, cx: &mut Context) -> Result<Set, ConversionError> {
        let a = self.lo.map(|e| e.round(Floor, cx)).transpose()?;
        let b = self.hi.map(|e| e.round(Ceiling, cx)).transpose()?;
        Ok(Set::new(a, b).weaken(Decoration::Trv))
    }
}

/// The sign components meet precisely when the target includes one
/// and the domain includes zero. A hull needs no interior rounding.
fn preimage(
    target: &Set,
    domain: &Set,
    separate: bool,
    cx: &mut Context,
) -> Result<(Set, Set), ConversionError> {
    if target.is_nai() || domain.is_nai() {
        return Ok((Set::nai(), Set::nai()));
    }
    let empty = (Set::empty(), Set::empty());
    let (Some((lo, hi)), Some(bounds)) = (target.as_bounds(), domain.as_bounds()) else {
        return Ok(empty);
    };
    let one = Decimal::ONE;
    if hi.is_some_and(|t| *t < one) {
        return Ok(empty);
    }
    let lower = lo.filter(|t| **t > one).unwrap_or(&one);
    let left = Part::clip(lower, hi, bounds, true, cx)?;
    let right = Part::clip(lower, hi, bounds, false, cx)?;
    let part = match (left, right) {
        (None, None) => return Ok(empty),
        (Some(p), None) | (None, Some(p)) => p,
        (Some(a), Some(b)) if separate && *lower > one => {
            return Ok((a.enclose(cx)?, b.enclose(cx)?));
        }
        (Some(a), Some(b)) => Part { lo: a.lo, hi: b.hi },
    };
    Ok((part.enclose(cx)?, Set::empty()))
}

impl ExtendedInterval<Decimal> {
    /// Enclose the hull of all x with cosh(x) in `self`. A target
    /// strictly below one gives empty. Every valid result has
    /// [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval as I};
    /// let c = I::new(Some(Decimal::ONE), Some(Decimal::new(125, 2)));
    /// let y = c.cosh_rev_with(&mut Context::new(4)?)?;
    /// let a = Decimal::new(6932, 4);
    /// assert_eq!(y.into_bounds(), Some((Some(-&a), Some(a))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Retained inverse boundaries have the working precision and
    /// representability limits of [`crate::Interval::acosh_with`].
    pub fn cosh_rev_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.cosh_rev_in_with(&Self::entire(), cx)
    }

    /// Enclose the hull of all x in `domain` with cosh(x) in `self`.
    /// Clip before forming the hull and rounding outward. Rounding
    /// can widen the bounds beyond `domain`. NaI takes precedence over
    /// empty and every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::cosh_rev_with`] apply to retained
    /// boundaries. An undecided comparison that exhausts working
    /// precision or available storage returns [`ConversionError::Range`]
    /// and raises [`Status::INSUFFICIENT_STORAGE`].
    pub fn cosh_rev_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        Ok(preimage(self, domain, false, cx)?.0)
    }

    /// Enclose both sign components in increasing order. A target
    /// containing one gives at most one component. Keep a real gap
    /// even if the rounded inner boundaries both reach zero.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::cosh_rev_with`] apply to retained inner
    /// and outer boundaries.
    pub fn cosh_rev_to_pair_with(&self, cx: &mut Context) -> Result<(Self, Self), ConversionError> {
        self.cosh_rev_to_pair_in_with(&Self::entire(), cx)
    }

    /// Enclose the ordered components of all x in `domain` with cosh(x)
    /// in `self`. A sole component is followed by empty. No solution
    /// gives two empty intervals. Either NaI gives two NaIs. All valid
    /// results have [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The comparison limits of [`Self::cosh_rev_in_with`] and boundary
    /// limits of [`Self::cosh_rev_to_pair_with`] apply.
    pub fn cosh_rev_to_pair_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        preimage(self, domain, true, cx)
    }
}
