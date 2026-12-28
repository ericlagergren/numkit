//! Reverse square on exact input and domain endpoints.

use core::cmp::Ordering;

use super::{Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, Rounding};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal, MAX_PRECISION, Status, interval::directed};
use crate::{DecimalArithmetic, DecimalConvert};

mod bounded;

/// A decorated result or domain.
type Set<T> = ExtendedInterval<T>;

/// Only comparison and final rounding depend on the endpoint format.
trait Work<T> {
    /// Exact square cached for one domain boundary.
    type Product;

    /// Compare x² to a nonnegative t without endpoint rounding.
    fn compare_square(
        &mut self,
        x: &T,
        t: &T,
        cache: &mut Option<Self::Product>,
    ) -> Result<Ordering, ConversionError>;

    /// Retain or round a clipping boundary.
    fn given(&mut self, x: &T, mode: Rounding) -> Result<T, ConversionError>;

    /// Round a nonnegative square root in one direction.
    fn root(&mut self, t: &T, mode: Rounding) -> Result<T, ConversionError>;
}

/// An unrounded finite preimage boundary.
enum Edge<'a, T> {
    /// A retained domain endpoint.
    Given(&'a T),
    /// Square root of a nonnegative endpoint, optionally negated.
    Root(&'a T, bool),
}

/// An absent edge denotes an unbounded side of this component.
struct Piece<'a, T> {
    /// Left boundary.
    lo: Option<Edge<'a, T>>,
    /// Right boundary.
    hi: Option<Edge<'a, T>>,
}

/// Cache the exact square of a domain endpoint only if needed.
struct Probe<'a, T, W: Work<T>> {
    /// Original, unrounded endpoint.
    value: &'a T,
    /// Shared by both comparisons on this side of the domain.
    square: Option<W::Product>,
}

/// The comparison must be conclusive before discarding a component.
#[cfg(feature = "alloc")]
const fn unavailable(cx: &mut Context) -> ConversionError {
    cx.raise(Status::INSUFFICIENT_STORAGE);
    ConversionError::Range
}

#[cfg(feature = "alloc")]
impl Work<Decimal> for Context {
    type Product = Decimal;

    fn compare_square(
        &mut self,
        x: &Decimal,
        t: &Decimal,
        cache: &mut Option<Decimal>,
    ) -> Result<Ordering, ConversionError> {
        if x.is_zero() {
            return Decimal::ZERO
                .partial_cmp(t)
                .ok_or_else(|| unavailable(self));
        }
        // For adjusted(x) = e the square has adjusted exponent 2e or 2e+1.
        let e = 2 * x.adjusted();
        if t.is_zero() || t.adjusted() < e {
            return Ok(Ordering::Greater);
        }
        if t.adjusted() > e + 1 {
            return Ok(Ordering::Less);
        }
        if x.precision() > MAX_PRECISION / 2 {
            return Err(unavailable(self));
        }
        let product: &Decimal = cache.get_or_insert_with(|| {
            let mut exact = Context::DEFAULT;
            exact.product(x, x)
        });
        product.partial_cmp(t).ok_or_else(|| unavailable(self))
    }

    fn given(&mut self, x: &Decimal, mode: Rounding) -> Result<Decimal, ConversionError> {
        directed(self, mode, |c| c.round(x))
    }

    fn root(&mut self, t: &Decimal, mode: Rounding) -> Result<Decimal, ConversionError> {
        directed(self, mode, |c| c.sqrt_round(t, mode))
    }
}

impl<'a, T: DecimalArithmetic, W: Work<T>> Probe<'a, T, W> {
    /// Start with no product allocation.
    const fn new(value: &'a T) -> Self {
        Self {
            value,
            square: None,
        }
    }

    /// Compare the domain endpoint with an exact candidate edge.
    fn compare(&mut self, edge: &Edge<'_, T>, cx: &mut W) -> Result<Ordering, ConversionError> {
        let x = self.value;
        match edge {
            Edge::Given(y) => x.partial_cmp(*y).ok_or(ConversionError::Invalid),
            Edge::Root(t, negative) => {
                if !x.is_zero() && x.is_sign_negative() != *negative {
                    return Ok(if *negative {
                        Ordering::Greater
                    } else {
                        Ordering::Less
                    });
                }
                let order = cx.compare_square(x, t, &mut self.square)?;
                Ok(if *negative { order.reverse() } else { order })
            }
        }
    }
}

impl<T: DecimalArithmetic> Edge<'_, T> {
    /// Negation reverses the rounding direction. The roots of zero
    /// approach from opposite sides regardless of the target zero sign.
    fn round(self, mode: Rounding, cx: &mut impl Work<T>) -> Result<T, ConversionError> {
        match self {
            Self::Given(v) => cx.given(v, mode),
            Self::Root(t, negative) => {
                let mode = match (negative, mode) {
                    (true, Floor) => Ceiling,
                    (true, Ceiling) => Floor,
                    _ => mode,
                };
                let mut y = cx.root(t, mode)?;
                if y.is_zero() {
                    y = y.try_abs()?;
                }
                if negative {
                    y = y.try_neg()?;
                }
                Ok(y)
            }
        }
    }
}

impl<'a, T: DecimalArithmetic + DecimalConvert> Piece<'a, T> {
    /// Clip both sides exactly. On equality prefer the domain endpoint.
    fn clip<W: Work<T>>(
        mut self,
        lower: &mut Option<Probe<'a, T, W>>,
        upper: &mut Option<Probe<'a, T, W>>,
        cx: &mut W,
    ) -> Result<Option<Self>, ConversionError> {
        if let Some(a) = lower {
            if let Some(h) = &self.hi
                && a.compare(h, cx)?.is_gt()
            {
                return Ok(None);
            }
            let order = self.lo.as_ref().map(|e| a.compare(e, cx)).transpose()?;
            if order != Some(Ordering::Less) {
                self.lo = Some(Edge::Given(a.value));
            }
        }
        if let Some(b) = upper {
            if let Some(l) = &self.lo
                && b.compare(l, cx)?.is_lt()
            {
                return Ok(None);
            }
            let order = self.hi.as_ref().map(|e| b.compare(e, cx)).transpose()?;
            if order != Some(Ordering::Greater) {
                self.hi = Some(Edge::Given(b.value));
            }
        }
        Ok(Some(self))
    }

    /// Round only the selected edges and return a Trv enclosure.
    fn enclose(self, cx: &mut impl Work<T>) -> Result<Set<T>, ConversionError> {
        let lo = self.lo.map(|e| e.round(Floor, cx)).transpose()?;
        let hi = self.hi.map(|e| e.round(Ceiling, cx)).transpose()?;
        Ok(ExtendedInterval::new(lo, hi).weaken(Decoration::Trv))
    }
}

/// Build the exact sign components and defer all root evaluations until
/// after clipping. An absent second component is the empty interval.
fn preimage<T: DecimalArithmetic + DecimalConvert>(
    target: &Set<T>,
    domain: &Set<T>,
    separate: bool,
    cx: &mut impl Work<T>,
) -> Result<(Set<T>, Set<T>), ConversionError> {
    if target.is_nai() || domain.is_nai() {
        return Ok((Set::nai(), Set::nai()));
    }
    let empty = (Set::empty(), Set::empty());
    let (Some((lo, hi)), Some((a, b))) = (target.as_bounds(), domain.as_bounds()) else {
        return Ok(empty);
    };
    if hi.is_some_and(|v| v.is_sign_negative() && !v.is_zero()) {
        return Ok(empty);
    }

    let mut lower = a.map(Probe::new);
    let mut upper = b.map(Probe::new);
    let mut outer = Piece {
        lo: hi.map(|v| Edge::Root(v, true)),
        hi: hi.map(|v| Edge::Root(v, false)),
    };
    let mut positive = None;
    if let Some(t) = lo.filter(|v| !v.is_sign_negative() && !v.is_zero()) {
        positive = Some(Piece {
            lo: Some(Edge::Root(t, false)),
            hi: outer.hi.take(),
        });
        outer.hi = Some(Edge::Root(t, true));
    }
    let left = outer.clip(&mut lower, &mut upper, cx)?;
    let right = match positive {
        Some(p) => p.clip(&mut lower, &mut upper, cx)?,
        None => None,
    };
    let first = match (left, right) {
        (None, None) => return Ok(empty),
        (Some(p), None) | (None, Some(p)) => p,
        (Some(a), Some(b)) if separate => return Ok((a.enclose(cx)?, b.enclose(cx)?)),
        (Some(a), Some(b)) => Piece { lo: a.lo, hi: b.hi },
    };
    Ok((first.enclose(cx)?, Set::empty()))
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Enclose the hull of all real x such that x² belongs to `self`.
    /// Every valid result has [`Decoration::Trv`]. Only the outer
    /// boundaries need to be representable.
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval};
    /// let squares = ExtendedInterval::new(Some(Decimal::from(2)), Some(Decimal::from(4)));
    /// let hull = squares.square_rev_with(&mut { Context::UNLIMITED })?;
    /// let two = Decimal::from(2);
    /// assert_eq!(hull.into_bounds(), Some((Some(-&two), Some(two))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A required finite boundary must fit the context. An exact
    /// context rejects an irrational root.
    pub fn square_rev_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.square_rev_in_with(&Self::entire(), cx)
    }

    /// Enclose the hull of all x in `domain` such that x² belongs to
    /// `self`. Clip each exact component before forming the hull and
    /// rounding it outward. Rounding can widen the result beyond
    /// `domain`. Every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The boundary restrictions of [`Self::square_rev_with`] apply.
    /// An exact comparison requiring a domain coefficient longer than
    /// half [`MAX_PRECISION`] returns [`ConversionError::Range`] and raises
    /// [`Status::INSUFFICIENT_STORAGE`] if exponents alone do not suffice.
    pub fn square_rev_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        Ok(preimage(self, domain, false, cx)?.0)
    }

    /// Enclose the components of all x whose squares belong to `self`.
    /// Keep separate components in increasing order even when their
    /// outward bounds meet. A single component is followed by empty.
    /// NaI gives two NaIs. Every valid component has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Both inner and outer boundaries have the representability
    /// requirements of [`Self::square_rev_with`].
    pub fn square_rev_to_pair_with(
        &self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        self.square_rev_to_pair_in_with(&Self::entire(), cx)
    }

    /// Enclose the exact components inside `domain`, using the order
    /// and decorations of [`Self::square_rev_to_pair_with`]. An empty
    /// intersection gives two empty intervals. Either NaI gives two NaIs.
    ///
    /// # Errors
    ///
    /// The comparison limits of [`Self::square_rev_in_with`] apply.
    /// All retained finite boundaries must fit the context.
    pub fn square_rev_to_pair_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        preimage(self, domain, true, cx)
    }
}
