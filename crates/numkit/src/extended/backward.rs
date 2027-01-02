//! Contract a domain against an exponential or logarithm constraint.
//! Decide order on the original operands before rounding the surviving edges.

use core::cmp::Ordering;

use super::{Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, Rounding};
use crate::{Context, Decimal, Status, interval::directed};

/// A domain, target, or result.
type Set = ExtendedInterval<Decimal>;

/// Comparison failure never certifies an empty intersection.
const fn unresolved(cx: &mut Context) -> ConversionError {
    cx.raise(Status::INSUFFICIENT_STORAGE);
    ConversionError::Range
}

/// Compare x with ln(t) for finite x and strictly positive finite t.
/// For t ≠ 1 the certified directed results are inexact. Thus x equal
/// to the floor is strictly below ln(t), and similarly for the ceiling.
fn compare_log(x: &Decimal, t: &Decimal, cx: &mut Context) -> Result<Ordering, ConversionError> {
    if *t == Decimal::ONE {
        return x
            .partial_cmp(&Decimal::ZERO)
            .ok_or(ConversionError::Invalid);
    }
    if *t < Decimal::ONE && *x >= Decimal::ZERO {
        return Ok(Ordering::Greater);
    }
    if *t > Decimal::ONE && *x <= Decimal::ZERO {
        return Ok(Ordering::Less);
    }
    let mut digits = 16usize;
    loop {
        if !crate::coeff::fits(digits as u64) {
            return Err(unresolved(cx));
        }
        let scratch = Context::new(digits).map_err(|_| unresolved(cx))?;
        let mut bound = |mode| {
            let mut work = scratch.with_rounding(mode);
            let y = work.ln_certified(t);
            if y.is_finite() && work.status().contains(Status::INEXACT) {
                Ok(y)
            } else {
                Err(unresolved(cx))
            }
        };
        if *x <= bound(Floor)? {
            return Ok(Ordering::Less);
        }
        if *x >= bound(Ceiling)? {
            return Ok(Ordering::Greater);
        }
        if digits == Context::MAX_PRECISION {
            return Err(unresolved(cx));
        }
        digits = digits
            .checked_mul(2)
            .map_or(Context::MAX_PRECISION, |next| {
                next.min(Context::MAX_PRECISION)
            });
    }
}

/// Forward function under the constraint.
#[derive(Clone, Copy)]
enum Function {
    /// exp(x) belongs to the target.
    Exp,
    /// ln(x) belongs to the target.
    Ln,
}

/// An unrounded endpoint after exact clipping.
enum Edge<'a> {
    /// Attained domain endpoint.
    Given(&'a Decimal),
    /// Inverse image of a finite target endpoint.
    Inverse(&'a Decimal),
    /// Missing domain and target bounds on this side.
    Limit,
}

impl Function {
    /// Compare a domain endpoint x with the exact inverse image of t.
    /// Comparing through ln avoids overflow even when exp(t) is huge.
    fn compare(
        self,
        x: &Decimal,
        t: &Decimal,
        cx: &mut Context,
    ) -> Result<Ordering, ConversionError> {
        match self {
            Self::Exp => compare_log(x, t, cx),
            Self::Ln => Ok(compare_log(t, x, cx)?.reverse()),
        }
    }

    /// Select the more restrictive endpoint. Prefer the domain on
    /// equality so a supplied signed zero keeps its sign.
    fn edge<'a>(
        self,
        x: Option<&'a Decimal>,
        t: Option<&'a Decimal>,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Edge<'a>, ConversionError> {
        if let Some(x) = x {
            let keep = match t {
                None => true,
                Some(t) => {
                    let order = self.compare(x, t, cx)?;
                    if mode == Floor {
                        !order.is_lt()
                    } else {
                        !order.is_gt()
                    }
                }
            };
            if keep {
                return Ok(Edge::Given(x));
            }
        }
        Ok(t.map_or(Edge::Limit, Edge::Inverse))
    }

    /// Only round after every comparison has succeeded. A log preimage
    /// with no lower bound in either operand closes at zero.
    fn round(
        self,
        edge: Edge<'_>,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Option<Decimal>, ConversionError> {
        match edge {
            Edge::Given(x) => directed(cx, mode, |c| c.round(x)).map(Some),
            Edge::Inverse(t) => directed(cx, mode, |c| match self {
                Self::Exp => c.ln_certified(t),
                Self::Ln => c.exp_certified(t),
            })
            .map(Some),
            Edge::Limit if matches!(self, Self::Ln) && mode == Floor => {
                directed(cx, mode, |c| c.round(&Decimal::ZERO)).map(Some)
            }
            Edge::Limit => Ok(None),
        }
    }

    /// Clip the exact inverse image to the supplied domain. Strict
    /// positivity applies to the exp target or to the ln domain.
    fn solve(self, target: &Set, domain: &Set, cx: &mut Context) -> Result<Set, ConversionError> {
        if target.is_nai() || domain.is_nai() {
            return Ok(Set::nai());
        }
        let (Some((mut lo, hi)), Some((mut a, b))) = (target.as_bounds(), domain.as_bounds())
        else {
            return Ok(Set::empty());
        };
        match self {
            Self::Exp => {
                if hi.is_some_and(|t| *t <= Decimal::ZERO) {
                    return Ok(Set::empty());
                }
                lo = lo.filter(|t| **t > Decimal::ZERO);
            }
            Self::Ln => {
                if b.is_some_and(|x| *x <= Decimal::ZERO) {
                    return Ok(Set::empty());
                }
                a = a.filter(|x| **x > Decimal::ZERO);
            }
        }
        if let (Some(x), Some(t)) = (b, lo)
            && self.compare(x, t, cx)?.is_lt()
        {
            return Ok(Set::empty());
        }
        if let (Some(x), Some(t)) = (a, hi)
            && self.compare(x, t, cx)?.is_gt()
        {
            return Ok(Set::empty());
        }
        let left = self.edge(a, lo, Floor, cx)?;
        let right = self.edge(b, hi, Ceiling, cx)?;
        let left = self.round(left, Floor, cx)?;
        let right = self.round(right, Ceiling, cx)?;
        Ok(Set::new(left, right).weaken(Decoration::Trv))
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose all real x such that exp(x) belongs to `self`. A
    /// nonpositive target has no solution. A target reaching zero and
    /// containing positive values gives a result unbounded below.
    /// Every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// A selected finite endpoint must fit the context. See
    /// [`Context::ln_certified`].
    pub fn exp_rev_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.exp_rev_in_with(&Self::entire(), cx)
    }

    /// Enclose all x in `domain` such that exp(x) belongs to `self`.
    /// Intersect before rounding outward. The result can widen beyond
    /// `domain`. Either NaI gives NaI. All valid results have
    /// [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval as I};
    /// let target = I::new(Some(Decimal::from(2)), Some(Decimal::from(2)));
    /// let x = Decimal::new(69, 2);
    /// let point = I::new(Some(x.clone()), Some(x));
    /// let mut cx = Context::new(2)?;
    /// assert!(target.exp_rev_in_with(&point, &mut cx)?.is_empty());
    /// assert!(cx.status().is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::exp_rev_with`] apply. An inconclusive
    /// comparison that exhausts working precision within
    /// [`Context::MAX_PRECISION`] or available storage returns
    /// [`ConversionError::Range`] and raises
    /// [`Status::INSUFFICIENT_STORAGE`].
    pub fn exp_rev_in_with(
        &self,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        Function::Exp.solve(self, domain, cx)
    }

    /// Enclose all positive x such that ln(x) belongs to `self`.
    /// An unbounded lower target gives a closed lower bound of zero.
    /// Every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// A selected finite endpoint must fit the context. See
    /// [`Context::exp_certified`].
    pub fn ln_rev_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.ln_rev_in_with(&Self::entire(), cx)
    }

    /// Enclose all positive x in `domain` such that ln(x) belongs to
    /// `self`. Intersect before taking the closure and rounding outward.
    /// A domain containing only zero has no solution. Either NaI gives
    /// NaI. Every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::ln_rev_with`] and the comparison
    /// limits of [`Self::exp_rev_in_with`] apply.
    pub fn ln_rev_in_with(&self, domain: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Function::Ln.solve(self, domain, cx)
    }
}
