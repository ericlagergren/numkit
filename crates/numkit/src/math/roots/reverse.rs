//! Recover real bases of integer powers with exact domain clipping.

use core::cmp::Ordering;

use super::{super::MATH_PLACES, Context, Decimal};
use crate::{
    ConversionError, Decoration, ExtendedInterval, Rounding,
    Rounding::{Ceiling, Floor},
    Status,
    interval::directed,
};

/// Degree cap for the exact comparisons used to clip inverse images.
const MAX_DEGREE: u32 = 1024;

/// Target, domain or outward enclosure.
type Set = ExtendedInterval<Decimal>;

/// Ordered edges, with missing finite endpoints where unbounded.
type Bounds<'a> = (Option<&'a Decimal>, Option<&'a Decimal>);

/// The work budget must suffice to decide the comparison exactly.
const fn limit(cx: &mut Context) -> ConversionError {
    cx.raise(Status::INSUFFICIENT_STORAGE);
    ConversionError::Range
}

/// Restrict one interval to a sign and order the original endpoints by
/// magnitude. A missing near endpoint means zero. Exclude a zero-only
/// side before taking the closure for a negative exponent.
fn magnitudes((lo, hi): Bounds<'_>, negative: bool, open: bool) -> Option<Bounds<'_>> {
    let (near, far) = if negative { (hi, lo) } else { (lo, hi) };
    let on_side = |x: &Decimal| {
        if x.is_zero() {
            !open
        } else {
            x.is_sign_negative() == negative
        }
    };
    if far.is_some_and(|x| !on_side(x)) {
        return None;
    }
    Some((near.filter(|x| on_side(x)), far))
}

/// The signed integer exponent, decomposed without negating i32::MIN.
#[derive(Clone, Copy)]
struct Power {
    /// Absolute exponent.
    degree: u32,
    /// Whether to solve for a reciprocal power.
    reciprocal: bool,
}

impl Power {
    /// Compare |x| with the root magnitude of |t|. For a negative
    /// exponent compare |x|^degree * |t| against one, avoiding division.
    fn compare(
        self,
        x: &Decimal,
        t: &Decimal,
        cx: &mut Context,
    ) -> Result<Ordering, ConversionError> {
        if !self.reciprocal && (self.degree == 1 || x.is_zero() || t.is_zero()) {
            return Ok(x.cmp_mag(t));
        }
        let one = Decimal::ONE;
        if t.cmp_mag(&one).is_eq() {
            return Ok(x.cmp_mag(&one));
        }
        if x.cmp_mag(&one).is_eq() {
            return Ok(if self.reciprocal {
                t.cmp_mag(&one)
            } else {
                one.cmp_mag(t)
            });
        }

        // Each factor with adjusted exponent e lies in [10^e,10^(e+1)).
        // Summing these exponents in i128 handles even extreme scales.
        let n = i128::from(self.degree);
        let mut low = n * i128::from(x.adjusted());
        let mut high = low + n - 1;
        let (rhs, extra) = if self.reciprocal {
            low += i128::from(t.adjusted());
            high += i128::from(t.adjusted()) + 1;
            (&one, t.precision())
        } else {
            (t, 0)
        };
        let top = i128::from(rhs.adjusted());
        if low > top {
            return Ok(Ordering::Greater);
        }
        if high < top {
            return Ok(Ordering::Less);
        }

        let degree = self.degree as usize;
        if x.precision() > MATH_PLACES.saturating_sub(extra) / degree {
            return Err(limit(cx));
        }
        let mut m = x.coeff.pow(degree);
        let mut e = n * i128::from(x.exponent());
        if self.reciprocal {
            m = m.mul(&t.coeff);
            e += i128::from(t.exponent());
        }
        let e = i64::try_from(e).map_err(|_| limit(cx))?;
        Ok(Decimal::raw(false, m, e).cmp_mag(rhs))
    }

    /// Restrict both operands to the required signs. On each side
    /// the inverse is monotone in magnitude, decreasing for n < 0.
    fn branch<'a>(
        self,
        target: Bounds<'a>,
        domain: Bounds<'a>,
        negative: bool,
        cx: &mut Context,
    ) -> Result<Option<Part<'a>>, ConversionError> {
        let target_negative = negative && !self.degree.is_multiple_of(2);
        let Some((small, large)) = magnitudes(target, target_negative, self.reciprocal) else {
            return Ok(None);
        };
        let Some((near, far)) = magnitudes(domain, negative, self.reciprocal) else {
            return Ok(None);
        };
        let (inner, outer) = if self.reciprocal {
            (large, small)
        } else {
            (small, large)
        };

        if let (Some(x), Some(t)) = (near, outer)
            && self.compare(x, t, cx)?.is_gt()
        {
            return Ok(None);
        }
        if let (Some(x), Some(t)) = (far, inner)
            && self.compare(x, t, cx)?.is_lt()
        {
            return Ok(None);
        }
        let lower = match (near, inner) {
            (Some(x), Some(t)) if self.compare(x, t, cx)?.is_lt() => Edge::Root(t, negative),
            (Some(x), _) => Edge::Given(x),
            (None, Some(t)) => Edge::Root(t, negative),
            (None, None) => Edge::Zero(negative),
        };
        let upper = match (far, outer) {
            (Some(x), Some(t)) if self.compare(x, t, cx)?.is_gt() => Some(Edge::Root(t, negative)),
            (Some(x), _) => Some(Edge::Given(x)),
            (None, t) => t.map(|v| Edge::Root(v, negative)),
        };
        let (lo, hi) = if negative {
            (upper, Some(lower))
        } else {
            (Some(lower), upper)
        };
        Ok(Some(Part { lo, hi }))
    }

    /// Apply the selected root only once, in the required direction.
    fn round(
        self,
        edge: Edge<'_>,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        let (t, negative) = match edge {
            Edge::Given(x) => return directed(cx, mode, |c| c.round(x)),
            Edge::Zero(sign) => {
                return directed(cx, mode, |c| c.round(&Decimal::ZERO.with_sign(sign)));
            }
            Edge::Root(t, sign) => (t, sign),
        };
        // The first power is the identity, including the sign of
        // any nonzero target. Avoid copying its coefficient.
        if self.degree == 1 && !self.reciprocal {
            return directed(cx, mode, |c| c.round(t)).map(|y| y.with_sign(negative));
        }
        let mode = match (negative, mode) {
            (true, Floor) => Ceiling,
            (true, Ceiling) => Floor,
            _ => mode,
        };
        if t.precision() > MATH_PLACES {
            return Err(limit(cx));
        }
        let magnitude = t.abs();
        let y = directed(cx, mode, |c| {
            if self.reciprocal {
                c.recip_nth_root(&magnitude, self.degree)
            } else {
                c.nth_root(&magnitude, self.degree)
            }
        })?;
        Ok(y.with_sign(negative))
    }
}

/// A finite boundary before rounding.
enum Edge<'a> {
    /// Exact endpoint of the original domain.
    Given(&'a Decimal),
    /// Inverse endpoint, with the sign of the base.
    Root(&'a Decimal, bool),
    /// Attained origin or limiting signed zero.
    Zero(bool),
}

/// One surviving component or the exact hull of both.
struct Part<'a> {
    /// Lower bound.
    lo: Option<Edge<'a>>,
    /// Upper bound.
    hi: Option<Edge<'a>>,
}

impl Part<'_> {
    /// Round only the retained finite edges.
    fn enclose(self, power: Power, cx: &mut Context) -> Result<Set, ConversionError> {
        let lo = self.lo.map(|e| power.round(e, Floor, cx)).transpose()?;
        let hi = self.hi.map(|e| power.round(e, Ceiling, cx)).transpose()?;
        Ok(Set::new(lo, hi).weaken(Decoration::Trv))
    }
}

/// Order the sign branches and join them only for a hull or when
/// zero itself is a solution. Even 0^0 equals one in interval pown.
fn preimage(
    c: &Set,
    n: i32,
    x: &Set,
    separate: bool,
    cx: &mut Context,
) -> Result<(Set, Set), ConversionError> {
    if c.is_nai() || x.is_nai() {
        return Ok((Set::nai(), Set::nai()));
    }
    let empty = (Set::empty(), Set::empty());
    let (Some(target), Some(domain)) = (c.as_bounds(), x.as_bounds()) else {
        return Ok(empty);
    };
    let p = Power {
        degree: n.unsigned_abs(),
        reciprocal: n < 0,
    };
    if p.degree > MAX_DEGREE {
        return Err(limit(cx));
    }
    if n == 0 {
        if !c.contains(Decimal::ONE) {
            return Ok(empty);
        }
        let z = Part {
            lo: domain.0.map(Edge::Given),
            hi: domain.1.map(Edge::Given),
        };
        return Ok((z.enclose(p, cx)?, Set::empty()));
    }
    let left = p.branch(target, domain, true, cx)?;
    let right = p.branch(target, domain, false, cx)?;
    let first = match (left, right) {
        (None, None) => return Ok(empty),
        (Some(z), None) | (None, Some(z)) => z,
        (Some(a), Some(b)) if separate && (n < 0 || !c.contains(Decimal::ZERO)) => {
            return Ok((a.enclose(p, cx)?, b.enclose(p, cx)?));
        }
        (Some(a), Some(b)) => Part { lo: a.lo, hi: b.hi },
    };
    Ok((first.enclose(p, cx)?, Set::empty()))
}

impl ExtendedInterval<Decimal> {
    /// Enclose the hull of all real x whose `n`th powers belong to
    /// `self`. The zeroth power is one, including at zero. Negative
    /// exponents exclude zero. Every valid result has [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval as I};
    /// let c = I::new(Some(Decimal::from(4)), Some(Decimal::from(16)));
    /// let z = c.pown_rev_with(-2, &mut { Context::UNLIMITED })?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(z.into_bounds(), Some((Some(-&half), Some(half))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// For nonempty operands the exponent magnitude must be at most
    /// 1,024. Selected roots are subject to [`Context::nth_root`] and
    /// [`Context::recip_nth_root`] precision and storage limits.
    pub fn pown_rev_with(&self, n: i32, cx: &mut Context) -> Result<Self, ConversionError> {
        self.pown_rev_in_with(n, &Self::entire(), cx)
    }

    /// Enclose the hull of all x in `domain` whose `n`th powers belong
    /// to `self`. Intersect before taking the hull and rounding outward.
    /// NaI propagates. Every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::pown_rev_with`] apply. An exact
    /// comparison needing a product budget beyond 100,000 digits
    /// returns [`ConversionError::Range`] with [`Status::INSUFFICIENT_STORAGE`].
    pub fn pown_rev_in_with(
        &self,
        n: i32,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        Ok(preimage(self, n, domain, false, cx)?.0)
    }

    /// Enclose the components in increasing order. Preserve a gap even
    /// when rounding or closure brings both inner endpoints to zero.
    /// A single component is followed by empty.
    ///
    /// # Errors
    ///
    /// The restrictions of [`Self::pown_rev_with`] apply to every
    /// retained boundary, including the inner ones.
    pub fn pown_rev_to_pair_with(
        &self,
        n: i32,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        self.pown_rev_to_pair_in_with(n, &Self::entire(), cx)
    }

    /// Enclose each exact component inside `domain` in increasing
    /// order. No solution gives two empty intervals. Either NaI gives
    /// two NaIs. Every valid component has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// The comparison and rounding limits of [`Self::pown_rev_in_with`]
    /// and [`Self::pown_rev_to_pair_with`] apply.
    pub fn pown_rev_to_pair_in_with(
        &self,
        n: i32,
        domain: &Self,
        cx: &mut Context,
    ) -> Result<(Self, Self), ConversionError> {
        preimage(self, n, domain, true, cx)
    }
}
