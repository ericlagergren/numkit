//! Division and reverse multiplication use the same signed quotient
//! branches. Delay rounding so clipping can discard impossible branches.

use core::cmp::Ordering;

use super::{
    Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, IntervalEndpoint, Rounding,
};
use crate::{
    bounded::{Value, product_256},
    fixed::fused_sum,
    traits::number::extended,
};

/// Expand all sealed bounded endpoint representations without rounding.
pub(super) fn exact<T: IntervalEndpoint>(x: T) -> Result<Value, ConversionError> {
    x.bounded()
        .map(|v| v.wide())
        .or_else(|| x.wide_word().map(|v| v.wide()))
        .or_else(|| extended(&x))
        .ok_or(ConversionError::Invalid)
}

/// Unrounded edge of a single quotient branch.
#[derive(Clone, Copy)]
enum Edge<T> {
    /// Missing bound on this side.
    Infinite,
    /// Zero approached at an infinite divisor, never attained.
    OpenZero,
    /// Attained endpoint, either zero or a clipping bound.
    Closed(T),
    /// Ratio with finite nonzero denominator.
    Ratio(T, T),
}

impl<T: IntervalEndpoint> Edge<T> {
    /// Compare a finite edge with x before directed rounding. For n/d
    /// compare n with x*d in a 512-bit accumulator, reversing for d < 0.
    fn compare(self, x: T) -> Result<Ordering, ConversionError> {
        let value = match self {
            Self::Infinite => return Err(ConversionError::Invalid),
            Self::OpenZero => T::ORIGIN,
            Self::Closed(v) => v,
            Self::Ratio(n, d) => {
                let (x, d) = (exact(x)?, exact(d)?);
                let minus = Value::new(x.neg == d.neg, product_256(x.m, d.m), x.e + d.e);
                let order = fused_sum(exact(n)?, minus, false).compare_zero();
                return Ok(if d.neg { order.reverse() } else { order });
            }
        };
        value.partial_cmp(&x).ok_or(ConversionError::Invalid)
    }

    /// Round only an endpoint that contributes to the final result.
    fn rounded(self, mode: Rounding) -> Result<Option<T>, ConversionError> {
        Ok(match self {
            Self::Infinite => None,
            Self::OpenZero => Some(T::ORIGIN),
            Self::Closed(x) => Some(x),
            Self::Ratio(n, d) => Some(n.quotient_bound(d, mode)?),
        })
    }
}

/// A nonempty quotient over one sign of divisor.
#[derive(Clone, Copy)]
struct Piece<T> {
    /// Lower endpoint or negative infinity.
    lo: Edge<T>,
    /// Upper endpoint or positive infinity.
    hi: Edge<T>,
}

impl<T: IntervalEndpoint> Piece<T> {
    /// For a negative denominator the quotient decreases in the numerator.
    /// The denominator nearest zero maximizes the absolute quotient.
    fn new((lo, hi): (Option<T>, Option<T>), negative: bool, near: T, far: Option<T>) -> Self {
        let edge = |lower: bool| {
            let Some(x) = (if lower != negative { lo } else { hi }) else {
                return Edge::Infinite;
            };
            if x.is_zero() {
                Edge::Closed(T::ORIGIN)
            } else if lower == (x.is_sign_negative() != negative) {
                if near.is_zero() {
                    Edge::Infinite
                } else {
                    Edge::Ratio(x, near)
                }
            } else {
                far.map_or(Edge::OpenZero, |y| Edge::Ratio(x, y))
            }
        };
        Self {
            lo: edge(true),
            hi: edge(false),
        }
    }

    /// Intersect with a closed domain. An open zero cannot supply a
    /// singleton solution even though an outward enclosure contains it.
    fn clip(mut self, (lo, hi): (Option<T>, Option<T>)) -> Result<Option<Self>, ConversionError> {
        if let Some(a) = lo {
            if !matches!(self.hi, Edge::Infinite) {
                let cmp = self.hi.compare(a)?;
                if cmp.is_lt() || (cmp.is_eq() && matches!(self.hi, Edge::OpenZero)) {
                    return Ok(None);
                }
            }
            if matches!(self.lo, Edge::Infinite) || self.lo.compare(a)?.is_lt() {
                self.lo = Edge::Closed(a);
            }
        }
        if let Some(b) = hi {
            if !matches!(self.lo, Edge::Infinite) {
                let cmp = self.lo.compare(b)?;
                if cmp.is_gt() || (cmp.is_eq() && matches!(self.lo, Edge::OpenZero)) {
                    return Ok(None);
                }
            }
            if matches!(self.hi, Edge::Infinite) || self.hi.compare(b)?.is_gt() {
                self.hi = Edge::Closed(b);
            }
        }
        Ok(Some(self))
    }

    /// Close a branch with outward rounding and cap its decoration.
    fn enclose(self, d: Decoration) -> Result<ExtendedInterval<T>, ConversionError> {
        Ok(ExtendedInterval::new(self.lo.rounded(Floor)?, self.hi.rounded(Ceiling)?).capped(d))
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Nonzero divisor branches in increasing order for a one-sign
    /// numerator. Mixed-sign numerators yield overlapping branches.
    fn pieces(self, divisor: Self) -> [Option<Piece<T>>; 2] {
        let (Some(n), Some((a, b))) = (self.bounds, divisor.bounds) else {
            return [None, None];
        };
        let z = T::ORIGIN;
        let neg = a
            .is_none_or(|x| x < z)
            .then(|| Piece::new(n, true, b.filter(|x| *x < z).unwrap_or(z), a));
        let pos = b
            .is_none_or(|x| x > z)
            .then(|| Piece::new(n, false, a.filter(|x| *x > z).unwrap_or(z), b));
        if n.1.is_some_and(|x| x < z) {
            [pos, neg]
        } else {
            [neg, pos]
        }
    }

    /// Ordinary division, retaining both branches even when they touch.
    pub(super) fn quotient_pair(self, divisor: Self) -> Result<(Self, Self), ConversionError> {
        if self.is_ill() || divisor.is_ill() {
            return Ok((Self::ill(), Self::ill()));
        }
        let d = if divisor.contains(T::ORIGIN) {
            Decoration::Trv
        } else {
            self.decoration.min(divisor.decoration)
        };
        let mut parts = self.pieces(divisor).into_iter().flatten();
        let mut next = || parts.next().map_or(Ok(Self::empty()), |p| p.enclose(d));
        Ok((next()?, next()?))
    }

    /// Enclose all x with b·x in `product` for some b in `self`.
    /// The factor comes first, as in IEEE 1788 `mulRevToPair(b, c)`.
    ///
    /// A single component is followed by an empty interval. Keep two
    /// rays in increasing order even when outward rounding closes the
    /// gap between them. If both inputs contain zero, *every* x works.
    /// An ill-formed operand makes both outputs ill-formed.
    ///
    /// With a zero-free factor the first component has the decoration of
    /// ordinary division. All other valid components have [Decoration::Trv].
    ///
    /// ```
    /// use numkit::{ExtendedInterval as I, Fixed32};
    /// let n = Fixed32::<0>::from_raw;
    /// let factor = I::new(Some(n(-2)),Some(n(1)));
    /// let product = I::new(Some(n(6)),Some(n(8)));
    /// let (left,right) = factor.try_mul_rev_to_pair(product)?;
    /// assert_eq!(left.bounds(),Some((None,Some(n(-3)))));
    /// assert_eq!(right.bounds(),Some((Some(n(6)),None)));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Each finite outward bound must fit the endpoint format.
    pub fn try_mul_rev_to_pair(self, product: Self) -> Result<(Self, Self), ConversionError> {
        if self.contains(T::ORIGIN) && product.contains(T::ORIGIN) {
            return Ok((Self::entire().capped(Decoration::Trv), Self::empty()));
        }
        product.quotient_pair(self)
    }

    /// Hull of all possible missing factors, with [Decoration::Trv] for
    /// valid inputs. See [Self::try_mul_rev_to_pair] for the two components.
    ///
    /// # Errors
    ///
    /// Finite outward hull bounds must fit the endpoint format.
    pub fn try_mul_rev(self, product: Self) -> Result<Self, ConversionError> {
        self.try_mul_rev_in(product, Self::entire())
    }

    /// Hull of all x in `domain` with b·x in `product` for some b in
    /// `self`. Intersect each branch with the domain **before** rounding
    /// and taking the hull. A domain in the gap can give the empty set.
    /// The result has [Decoration::Trv] for valid inputs.
    ///
    /// # Errors
    ///
    /// Only finite bounds of the clipped hull must fit the endpoint format.
    pub fn try_mul_rev_in(self, product: Self, domain: Self) -> Result<Self, ConversionError> {
        if self.is_ill() || product.is_ill() || domain.is_ill() {
            return Ok(Self::ill());
        }
        let Some(bounds) = domain.bounds else {
            return Ok(Self::empty());
        };
        if self.contains(T::ORIGIN) && product.contains(T::ORIGIN) {
            return Ok(domain.capped(Decoration::Trv));
        }
        let mut hull: Option<Piece<T>> = None;
        for part in product.pieces(self).into_iter().flatten() {
            if let Some(piece) = part.clip(bounds)? {
                // With two branches the product excludes zero. The
                // negative ray always precedes the positive ray.
                if let Some(first) = &mut hull {
                    first.hi = piece.hi;
                } else {
                    hull = Some(piece);
                }
            }
        }
        hull.map_or(Ok(Self::empty()), |p| p.enclose(Decoration::Trv))
    }
}
