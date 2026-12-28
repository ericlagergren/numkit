//! Division and reverse multiplication use the same signed quotient
//! branches. Delay rounding so clipping can discard impossible branches.

use core::cmp::Ordering;

use super::{
    Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, IntervalEndpoint, Rounding,
};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal, interval::directed};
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

impl<T: Copy + PartialOrd> Piece<T> {
    /// For a negative denominator the quotient decreases in the numerator.
    /// The denominator nearest zero maximizes the absolute quotient.
    fn new(
        (lo, hi): (Option<T>, Option<T>),
        negative: bool,
        near: T,
        far: Option<T>,
        zero: T,
    ) -> Self {
        let edge = |lower: bool| {
            let Some(x) = (if lower != negative { lo } else { hi }) else {
                return Edge::Infinite;
            };
            if x == zero {
                Edge::Closed(zero)
            } else if lower == ((x < zero) != negative) {
                if near == zero {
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

    /// Nonzero divisor branches in increasing order for a one-sign
    /// numerator. Mixed-sign numerators yield overlapping branches.
    fn pieces(
        numerator: Option<(Option<T>, Option<T>)>,
        divisor: Option<(Option<T>, Option<T>)>,
        z: T,
    ) -> [Option<Self>; 2] {
        let (Some(n), Some((a, b))) = (numerator, divisor) else {
            return [None, None];
        };
        let neg = a
            .is_none_or(|x| x < z)
            .then(|| Piece::new(n, true, b.filter(|x| *x < z).unwrap_or(z), a, z));
        let pos = b
            .is_none_or(|x| x > z)
            .then(|| Piece::new(n, false, a.filter(|x| *x > z).unwrap_or(z), b, z));
        if n.1.is_some_and(|x| x < z) {
            [pos, neg]
        } else {
            [neg, pos]
        }
    }

    /// Intersect with a closed domain. An open zero cannot supply a
    /// singleton solution even though an outward enclosure contains it.
    fn clip(
        mut self,
        (lo, hi): (Option<T>, Option<T>),
        compare: impl Fn(Edge<T>, T) -> Result<Ordering, ConversionError>,
    ) -> Result<Option<Self>, ConversionError> {
        if let Some(a) = lo {
            if !matches!(self.hi, Edge::Infinite) {
                let cmp = compare(self.hi, a)?;
                if cmp.is_lt() || (cmp.is_eq() && matches!(self.hi, Edge::OpenZero)) {
                    return Ok(None);
                }
            }
            if matches!(self.lo, Edge::Infinite) || compare(self.lo, a)?.is_lt() {
                self.lo = Edge::Closed(a);
            }
        }
        if let Some(b) = hi {
            if !matches!(self.lo, Edge::Infinite) {
                let cmp = compare(self.lo, b)?;
                if cmp.is_gt() || (cmp.is_eq() && matches!(self.lo, Edge::OpenZero)) {
                    return Ok(None);
                }
            }
            if matches!(self.hi, Edge::Infinite) || compare(self.hi, b)?.is_gt() {
                self.hi = Edge::Closed(b);
            }
        }
        Ok(Some(self))
    }

    /// Clip each sign branch before taking the hull. With two branches
    /// the product excludes zero, so the negative ray always comes first.
    fn clipped_hull(
        parts: [Option<Self>; 2],
        bounds: (Option<T>, Option<T>),
        compare: impl Fn(Edge<T>, T) -> Result<Ordering, ConversionError>,
    ) -> Result<Option<Self>, ConversionError> {
        let mut hull: Option<Self> = None;
        for part in parts.into_iter().flatten() {
            if let Some(piece) = part.clip(bounds, &compare)? {
                if let Some(first) = &mut hull {
                    first.hi = piece.hi;
                } else {
                    hull = Some(piece);
                }
            }
        }
        Ok(hull)
    }
}

impl<T: IntervalEndpoint> Piece<T> {
    /// Close a branch with outward rounding and cap its decoration.
    fn enclose(self, d: Decoration) -> Result<ExtendedInterval<T>, ConversionError> {
        Ok(ExtendedInterval::new(self.lo.rounded(Floor)?, self.hi.rounded(Ceiling)?).capped(d))
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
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
        let mut parts = Piece::pieces(self.bounds, divisor.bounds, T::ORIGIN)
            .into_iter()
            .flatten();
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
        let parts = Piece::pieces(product.bounds, self.bounds, T::ORIGIN);
        let hull = Piece::clipped_hull(parts, bounds, Edge::compare)?;
        hull.map_or(Ok(Self::empty()), |p| p.enclose(Decoration::Trv))
    }
}

#[cfg(feature = "alloc")]
impl Edge<&Decimal> {
    /// Compare n/d with x using the exact product from the fused kernel.
    /// Neither the rounding grid nor the context exponent bounds apply.
    fn compare_decimal(self, x: &Decimal) -> Result<Ordering, ConversionError> {
        let value = match self {
            Self::Infinite => return Err(ConversionError::Invalid),
            Self::OpenZero => &Decimal::ZERO,
            Self::Closed(v) => v,
            Self::Ratio(n, d) => {
                let mut work = Context::DEFAULT;
                let product = work.product(x, d);
                let order = n.partial_cmp(&product).ok_or(ConversionError::Invalid)?;
                return Ok(if d.is_sign_negative() {
                    order.reverse()
                } else {
                    order
                });
            }
        };
        value.partial_cmp(x).ok_or(ConversionError::Invalid)
    }

    /// Infinite divisor limits and attained zeros both close at zero.
    fn rounded_with(
        self,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Option<Decimal>, ConversionError> {
        Ok(match self {
            Self::Infinite => None,
            Self::OpenZero => Some(cx.round(&Decimal::ZERO)),
            Self::Closed(x) => Some(directed(cx, mode, |c| c.round(x))?),
            Self::Ratio(n, d) => Some(directed(cx, mode, |c| c.div(n, d))?),
        })
    }
}

#[cfg(feature = "alloc")]
impl Piece<&Decimal> {
    /// Round only the final, surviving bounds.
    fn enclose_with(
        self,
        d: Decoration,
        cx: &mut Context,
    ) -> Result<ExtendedInterval<Decimal>, ConversionError> {
        Ok(ExtendedInterval::new(
            self.lo.rounded_with(Floor, cx)?,
            self.hi.rounded_with(Ceiling, cx)?,
        )
        .capped(d))
    }
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Divide over the nonzero part of the divisor and enclose up to two
    /// components in increasing order. Close each branch outward, then
    /// join branches that overlap or touch. A zero-only divisor yields an
    /// empty interval. A divisor containing zero limits the decoration to
    /// [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval as I};
    /// let x = I::new(Some(Decimal::ONE), None);
    /// let y = I::new(Some(Decimal::from(-3)), Some(Decimal::from(2)));
    /// let (left, right) = x.div_split_with(&y, &mut Context::new(3)?)?;
    /// assert_eq!(left.into_bounds(), Some((None, Some(Decimal::new(-333, 3)))));
    /// assert_eq!(right.unwrap().into_bounds(), Some((Some(Decimal::new(5, 1)), None)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Each finite component bound must fit. An exact context rejects
    /// nonterminating quotients.
    pub fn div_split_with(
        &self,
        divisor: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Option<Self>), ConversionError> {
        let (a, b) = self.quotient_pair_with(divisor, cx)?;
        Ok(Self::join_quotient(a, b))
    }

    /// Keep the two closures separate for reverse multiplication.
    fn quotient_pair_with(
        &self,
        divisor: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        if self.is_ill() || divisor.is_ill() {
            return Ok((Self::ill(), Self::ill()));
        }
        let d = if divisor.contains(Decimal::ZERO) {
            Decoration::Trv
        } else {
            self.decoration.min(divisor.decoration)
        };
        let zero = Decimal::ZERO;
        let mut parts = Piece::pieces(self.as_bounds(), divisor.as_bounds(), &zero)
            .into_iter()
            .flatten();
        let mut next = || {
            parts
                .next()
                .map_or(Ok(Self::empty()), |p| p.enclose_with(d, cx))
        };
        Ok((next()?, next()?))
    }

    /// Hull of the quotient over the nonzero part of the divisor. When
    /// the divisor spans both signs and a nonzero numerator is possible,
    /// the hull is the entire line without evaluating any inner edges.
    ///
    /// # Errors
    ///
    /// Each finite hull bound must fit. See also [`Self::div_split_with`].
    pub fn div_with(&self, divisor: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if let (Some((a, b)), Some((lo, hi))) = (self.as_bounds(), divisor.as_bounds())
            && lo.is_none_or(|x| *x < Decimal::ZERO)
            && hi.is_none_or(|x| *x > Decimal::ZERO)
            && (a.is_none_or(|x| !x.is_zero()) || b.is_none_or(|x| !x.is_zero()))
        {
            return Ok(Self::entire().capped(Decoration::Trv));
        }
        let (left, right) = self.div_split_with(divisor, cx)?;
        Ok(match right {
            Some(r) => left.hull(r),
            None => left,
        })
    }

    /// Hull of reciprocals of all nonzero members.
    ///
    /// # Errors
    ///
    /// As for [`Self::div_with`].
    pub fn recip_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(Some(Decimal::ONE), Some(Decimal::ONE)).div_with(self, cx)
    }
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Enclose the missing factor x in b·x ∈ `product` for some b in `self`.
    /// Keep both rays in increasing order even when their rounded endpoints
    /// meet. A single component is followed by the empty set.
    ///
    /// When both operands contain zero, every x works. A zero-free known
    /// factor gives the first component the decoration of division. Other
    /// valid components have [`Decoration::Trv`]. NaI gives two NaIs.
    ///
    /// # Errors
    ///
    /// Required finite bounds must fit the context. An exact context
    /// rejects nonterminating quotients.
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval};
    /// let one = ExtendedInterval::new(Some(Decimal::ONE), Some(Decimal::ONE));
    /// let mut cx = Context::new(3)?;
    /// let (left, right) = ExtendedInterval::entire().mul_rev_to_pair_with(&one, &mut cx)?;
    /// assert_eq!(left.into_bounds(), Some((None, Some(Decimal::ZERO))));
    /// assert_eq!(right.into_bounds(), Some((Some(Decimal::ZERO), None)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn mul_rev_to_pair_with(
        &self,
        product: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        if self.contains(Decimal::ZERO) && product.contains(Decimal::ZERO) {
            return Ok((Self::entire().capped(Decoration::Trv), Self::empty()));
        }
        product.quotient_pair_with(self, cx)
    }

    /// Enclose the hull of all possible missing factors. Every valid
    /// result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Only the finite bounds of the hull must fit the context.
    pub fn mul_rev_with(&self, product: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.mul_rev_in_with(product, &Self::entire(), cx)
    }

    /// Enclose all missing factors in `domain`. Clip each component
    /// exactly, take the hull, then round its bounds outward. A coarse
    /// context can widen the result beyond the domain. Every valid result
    /// has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Required finite bounds must fit the context. An exact context
    /// rejects nonterminating quotients.
    pub fn mul_rev_in_with(
        &self,
        product: &Self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        if self.is_ill() || product.is_ill() || domain.is_ill() {
            return Ok(Self::ill());
        }
        let Some(bounds) = domain.as_bounds() else {
            return Ok(Self::empty());
        };
        let zero = Decimal::ZERO;
        let hull = if self.contains(Decimal::ZERO) && product.contains(Decimal::ZERO) {
            Some(Piece {
                lo: bounds.0.map_or(Edge::Infinite, Edge::Closed),
                hi: bounds.1.map_or(Edge::Infinite, Edge::Closed),
            })
        } else {
            let parts = Piece::pieces(product.as_bounds(), self.as_bounds(), &zero);
            Piece::clipped_hull(parts, bounds, Edge::compare_decimal)?
        };
        hull.map_or(Ok(Self::empty()), |p| p.enclose_with(Decoration::Trv, cx))
    }
}
