//! Bracket the inverse of either regularized gamma tail.

use super::endpoint;
use crate::{
    Context, ConversionError, Decimal, DecimalSum, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

mod half;
mod quantiles;

/// Apply a positive scale directly to a working bracket endpoint.
/// Directed overflow is an arithmetic error even if rounding down
/// would return the largest finite decimal.
fn rescale(value: &Decimal, scale: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let x = if *scale == Decimal::ONE {
        cx.round(value)
    } else {
        cx.mul(value, scale)
    };
    let failed = Status::OVERFLOW | Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION;
    if !x.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Arithmetic(ConversionError::Range));
    }
    Ok(x)
}

/// A finite probability endpoint before rounding, as center plus offset.
type Point = (Decimal, Decimal);

/// Endpoints in order of increasing quantile. Missing endpoints stand
/// for zero at the low end and an open infinite limit at the high end.
struct Support {
    /// Endpoint of the least quantile.
    low: Option<Point>,
    /// Endpoint of the greatest quantile.
    high: Option<Point>,
    /// Whether the input also holds values outside the domain.
    partial: bool,
}

/// The closed endpoint is 0 for P and 1 for Q. Exact ball membership
/// distinguishes contact from a gap. Since 1 is representable, rounding
/// down to 1 or more proves that c - r ≥ 1 and rounding up past 1
/// proves that c + r > 1.
fn support(set: &RealSet, upper: bool) -> Result<Option<Support>, RealError> {
    let (l, h, partial) = match set {
        RealSet::Empty => return Ok(None),
        RealSet::Interval(i) => {
            let (a, b) = i.as_bounds();
            if *a > Decimal::ONE || *b < Decimal::ZERO {
                return Ok(None);
            }
            if (upper && b.is_zero()) || (!upper && *a == Decimal::ONE) {
                return Ok(None);
            }
            let l = (*a > Decimal::ZERO).then(|| (a.clone(), Decimal::ZERO));
            let h = (*b < Decimal::ONE).then(|| (b.clone(), Decimal::ZERO));
            (l, h, *a < Decimal::ZERO || *b > Decimal::ONE)
        }
        RealSet::Ball(ball) => {
            let c = ball.center();
            let r = ball.radius();
            let zero = ball.contains(&Decimal::ZERO);
            let one = ball.contains(&Decimal::ONE);
            if (*c < Decimal::ZERO && !zero) || (*c > Decimal::ONE && !one) {
                return Ok(None);
            }
            if upper && *c == -r {
                return Ok(None);
            }
            if !upper && one && *c >= Decimal::ONE && c > r {
                let mut down = Context::DEFAULT.with_rounding(Rounding::Floor);
                let left = down.sub(c, r);
                if !left.is_finite() {
                    return Err(RealError::Limit);
                }
                if left >= Decimal::ONE {
                    return Ok(None);
                }
            }
            let mut up = Context::DEFAULT.with_rounding(Rounding::Ceiling);
            let partial = c < r || *c > Decimal::ONE || (one && up.add(c, r) > Decimal::ONE);
            let l = (!zero).then(|| (c.clone(), -r));
            let h = (!one).then(|| (c.clone(), r.clone()));
            (l, h, partial)
        }
    };
    let (low, high) = if upper { (h, l) } else { (l, h) };
    Ok(Some(Support { low, high, partial }))
}

/// Round the original probability or its complement only once.
fn coordinate(at: &Point, flip: bool, cx: &mut Context) -> Result<Decimal, RealError> {
    let (c, offset) = at;
    if !flip {
        if offset.is_zero() {
            return Ok(cx.round(c));
        }
        return Ok(cx.add(c, offset));
    }
    if offset.is_zero() {
        return Ok(cx.sub(&Decimal::ONE, c));
    }
    let mut sum = DecimalSum::new();
    sum.push(&Decimal::ONE)?;
    if !c.is_zero() {
        sum.push(&(-c))?;
    }
    sum.push(&(-offset))?;
    Ok(sum.finish_round(cx))
}

/// Find an upper bound on the root for 10^-1000 ≤ t ≤ 1/2.
/// For a lower tail use P(n,x) ≥ x^n/(3n!) on [0,1]. Otherwise
/// Q(n,x) ≤ 2^(n−1) exp(−x/2) supplies both remaining bounds.
fn start(n: u32, t: &Decimal, upper: bool) -> Result<Decimal, RealError> {
    let k = i32::try_from(-t.adjusted()).map_err(|_| RealError::Limit)?;
    if upper {
        return Ok(Decimal::from(2 * (i64::from(n) + 3 * i64::from(k))));
    }
    let scale = (k - 1) / n as i32;
    let bound = Decimal::new(3 * i128::from(n), scale);
    if bound <= Decimal::ONE {
        Ok(bound)
    } else {
        Ok(Decimal::from(2 * n))
    }
}

/// Trial points must lie strictly inside the current bracket.
fn midpoint(lo: &Decimal, hi: &Decimal, cx: &mut Context) -> Result<Decimal, RealError> {
    let sum = cx.add(lo, hi);
    let mid = cx.mul(&sum, &Decimal::new(5, 1));
    if !mid.is_finite() || mid <= *lo || mid >= *hi {
        return Err(RealError::Unresolved);
    }
    Ok(mid)
}

/// Compare directly with the requested small tail. The direction of
/// the comparison reverses for Q. A false answer proves nothing.
fn proves(
    x: &Decimal,
    t: &Decimal,
    n: u32,
    upper: bool,
    left: bool,
    work: Context,
) -> Result<bool, RealError> {
    if left ^ upper {
        let high = work.with_rounding(Rounding::Ceiling);
        Ok(endpoint(n, x, upper, high, 256)? <= *t)
    } else {
        let low = work.with_rounding(Rounding::Floor);
        Ok(endpoint(n, x, upper, low, 256)? >= *t)
    }
}

/// Keep an enclosing bracket throughout, including ambiguous midpoint
/// comparisons. Return just the side needed by the caller.
fn solve(
    at: &Point,
    df: u32,
    upper: bool,
    high: bool,
    mut work: Context,
) -> Result<Decimal, RealError> {
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let original = coordinate(at, false, &mut up)?;
    let flip = original > Decimal::new(5, 1);
    let higher = if flip {
        coordinate(at, true, &mut up)?
    } else {
        original
    };
    let upper = upper ^ flip;
    // Only an exact zero can round up to zero. This also handles
    // measurements touching the domain at the closed endpoint alone.
    if !upper && higher.is_zero() {
        return Ok(Decimal::ZERO);
    }
    let lower = coordinate(at, flip, &mut down)?;
    if !lower.is_finite() || !higher.is_finite() || lower < Decimal::new(1, 1000) {
        return Err(RealError::Limit);
    }
    let t = if high ^ upper { higher } else { lower };
    if !df.is_multiple_of(2) {
        return half::solve(t, df, upper, high, work);
    }
    let n = df / 2;
    let mut lo = Decimal::ZERO;
    let mut hi = start(n, &t, upper)?;
    let digits = work.precision() as i64 - 12;
    for _ in 0..4 * work.precision() {
        if !lo.is_zero() {
            let width = up.sub(&hi, &lo);
            if width.is_finite() && width.adjusted() < lo.adjusted() - digits {
                return Ok(if high { hi } else { lo });
            }
        }
        let mid = midpoint(&lo, &hi, &mut work)?;
        if proves(&mid, &t, n, upper, true, work)? {
            lo = mid;
        } else if proves(&mid, &t, n, upper, false, work)? {
            hi = mid;
        } else {
            let a = midpoint(&lo, &mid, &mut work)?;
            let b = midpoint(&mid, &hi, &mut work)?;
            if !proves(&a, &t, n, upper, true, work)? || !proves(&b, &t, n, upper, false, work)? {
                return Err(RealError::Unresolved);
            }
            lo = a;
            hi = b;
        }
    }
    Err(RealError::Unresolved)
}

impl RealSet {
    /// Enclose the increasing inverse of [`Self::gamma_p_at`] for
    /// probabilities in [0, 1). Inputs reaching 1 from within have
    /// a partial image with no finite upper bound.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let ray = PartialRange::AtLeast(Decimal::ZERO);
    /// assert_eq!(p.gamma_p_inv_at(3, 16)?, SetImage::Partial(ray));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires shape 1 through 64 and 1 through 34 output digits.
    /// A zero shape gives [`RealError::Domain`]. Interior endpoints
    /// must be at least 10⁻¹⁰⁰⁰ from both 0 and 1. Limits, including
    /// exponential certification, give [`RealError::Limit`]. A stalled
    /// bracket gives [`RealError::Unresolved`]. Arithmetic errors propagate.
    pub fn gamma_p_inv_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_inverse(n.saturating_mul(2), &Decimal::ONE, precision, false)
    }

    /// Enclose the decreasing inverse of [`Self::gamma_q_at`] for
    /// probabilities in (0, 1]. A small upper probability is used
    /// directly. Inputs reaching 0 from within give an unbounded ray.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::gamma_p_inv_at`].
    pub fn gamma_q_inv_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_inverse(n.saturating_mul(2), &Decimal::ONE, precision, true)
    }

    /// The shape is df/2. Solve at unit scale, then round outward
    /// at the requested scale.
    fn gamma_inverse(
        &self,
        df: u32,
        scale: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if df == 0 {
            return Err(RealError::Domain);
        }
        if df > 128 || !(1..=34).contains(&precision) {
            return Err(RealError::Limit);
        }
        if matches!(self, Self::Empty) {
            return Ok(SetImage::Empty);
        }
        let Some(input) = support(self, upper)? else {
            return Ok(SetImage::Undefined);
        };
        let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let low = match input.low {
            Some(x) => solve(&x, df, upper, false, work)?,
            None => Decimal::ZERO,
        };
        let low = rescale(&low, scale, out.with_rounding(Rounding::Floor))?;
        let Some(at) = input.high else {
            return Ok(SetImage::Partial(PartialRange::AtLeast(low)));
        };
        let high = solve(&at, df, upper, true, work)?;
        let high = rescale(&high, scale, out.with_rounding(Rounding::Ceiling))?;
        let range = Bounds::new(low, high)?;
        Ok(if input.partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
