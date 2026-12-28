//! Complete Euler beta on independent measurements of its two shapes.

use super::{super::evaluate::log, Scale, checked, log_gamma};
use crate::{
    Context, Decimal, Rounding,
    discrete::binomial,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Maximum supported value for either shape.
const MAX_SHAPE: Decimal = Decimal::new(1, -6);

/// Test the original measurement before arithmetic on either axis.
fn positive(x: &RealSet) -> bool {
    match x {
        RealSet::Empty => false,
        RealSet::Interval(i) => *i.as_bounds().1 > Decimal::ZERO,
        RealSet::Ball(b) => *b.center() > -b.radius(),
    }
}

/// A partial image needs only the upper argument on each axis.
fn ends(x: &RealSet, full: bool, work: Context) -> Result<(Option<Decimal>, Decimal), RealError> {
    let (lo, hi) = match x {
        RealSet::Empty => return Err(RealError::Domain),
        RealSet::Interval(i) => {
            let (a, b) = i.as_bounds();
            (full.then(|| a.clone()), b.clone())
        }
        RealSet::Ball(b) => {
            let (c, r) = (b.center(), b.radius());
            if r.is_zero() {
                (full.then(|| c.clone()), c.clone())
            } else {
                let lo = full.then(|| work.with_rounding(Rounding::Floor).sub(c, r));
                let hi = work.with_rounding(Rounding::Ceiling).add(c, r);
                (lo, hi)
            }
        }
    };
    let invalid = |x: &Decimal| !x.is_finite() || *x <= Decimal::ZERO || *x > MAX_SHAPE;
    if invalid(&hi) || lo.as_ref().is_some_and(invalid) {
        return Err(RealError::Limit);
    }
    Ok((lo, hi))
}

/// B(1,y) = 1/y. For integer shapes use
/// 1/B(x,y) = (x+y−1) binomial(x+y−2, x−1).
fn denominator(x: &Decimal, y: &Decimal) -> Result<Option<Decimal>, RealError> {
    if *x == Decimal::ONE {
        return Ok(Some(y.clone()));
    }
    if *y == Decimal::ONE {
        return Ok(Some(x.clone()));
    }
    let small = |v: &Decimal| *v <= Decimal::from(256) && v.is_integer();
    if small(x) && small(y) {
        let a = u32::try_from(x).map_err(|_| RealError::Limit)?;
        let b = u32::try_from(y).map_err(|_| RealError::Limit)?;
        let n = a + b - 1;
        return Ok(Some(Decimal::from(binomial(n - 1, a - 1)? * n)));
    }
    Ok(None)
}

/// Keep the displacement from one when −ln y would lose its sign.
/// For d = y−1 the bounds d/y ≤ ln y ≤ d hold on both sides.
fn negative_log(y: Decimal, mut work: Context) -> Result<Bounds, RealError> {
    let close = y >= Decimal::new(5, 1) && y <= Decimal::new(15, 1);
    let t = Bounds::singleton(y)?;
    if close {
        let d = t.sub_with(&Bounds::singleton(Decimal::ONE)?, &mut work)?;
        let (a, b) = d.as_bounds();
        if a.adjusted().max(b.adjusted()) < -(work.precision() as i64) {
            return Ok(d.div_with(&t, &mut work)?.hull(d).try_neg()?);
        }
    }
    Ok(log(&t, work)?.try_neg()?)
}

/// Bound ln Γ(x+y) on the outward sum. Near zero keep the full
/// working precision since the logarithm may have 19 integer digits.
fn sum_log(x: &Decimal, y: &Decimal, p: usize, work: Context) -> Result<Bounds, RealError> {
    let a = work.with_rounding(Rounding::Floor).add(x, y);
    let b = work.with_rounding(Rounding::Ceiling).add(x, y);
    if a <= Decimal::ZERO || !b.is_finite() {
        return Err(RealError::Limit);
    }
    if a == b {
        return log_gamma(&a, p);
    }
    if b <= Decimal::ONE {
        return Ok(log_gamma(&a, p)?.hull(log_gamma(&b, p)?));
    }
    // The sum enclosure can contain the stationary point.
    let out = Context::new(p + 16).map_err(|_| RealError::Limit)?;
    match Scale::Log.image(Some(&a), &b, out)? {
        SetImage::Defined(z) => Ok(z),
        _ => Err(RealError::Unresolved),
    }
}

/// Intersect with elementary integral bounds. B(x,y) approaches 1/x
/// near x = 0. If both shapes are small, the recurrence
/// B(x,y) = B(x+1,y) + B(x,y+1) gives an upper bound 1/y + 1/x.
fn tighten(
    x: &Decimal,
    y: &Decimal,
    mut lo: Decimal,
    mut hi: Decimal,
    out: Context,
) -> Result<Bounds, RealError> {
    let mut up = out.with_rounding(Rounding::Ceiling);
    let mut down = out.with_rounding(Rounding::Floor);
    for (a, b) in [(x, y), (y, x)] {
        if *b >= Decimal::ONE {
            let bound = up.div(&Decimal::ONE, a);
            if bound < hi {
                hi = bound;
            }
        } else {
            let bound = down.div(&Decimal::ONE, a);
            if bound > lo {
                lo = bound;
            }
        }
    }
    if *x < Decimal::ONE && *y < Decimal::ONE {
        let a = up.div(&Decimal::ONE, x);
        let b = up.div(&Decimal::ONE, y);
        let bound = up.add(&a, &b);
        if bound < hi {
            hi = bound;
        }
    }
    Ok(Bounds::new(lo, hi)?)
}

impl Scale {
    /// Evaluate beta or its logarithm at a pair of positive shapes.
    fn beta_point(self, x: &Decimal, y: &Decimal, mut out: Context) -> Result<Bounds, RealError> {
        let p = out.precision();
        let mut work = Context::new(p + 32).map_err(|_| RealError::Limit)?;
        if let Some(d) = denominator(x, y)? {
            return Ok(match self {
                Self::Natural => Bounds::singleton(d)?.recip_with(&mut out)?,
                Self::Log => negative_log(d, work)?.round_with(&mut out)?,
            });
        }
        let sum = log_gamma(x, p)?.add_with(&log_gamma(y, p)?, &mut work)?;
        let diff = sum.sub_with(&sum_log(x, y, p, work)?, &mut work)?;
        let (l, h) = diff.into_bounds();
        let a = self.finish(&l, out.with_rounding(Rounding::Floor))?;
        let b = self.finish(&h, out.with_rounding(Rounding::Ceiling))?;
        match self {
            Self::Natural => tighten(x, y, a, b, out),
            Self::Log => Ok(Bounds::new(a, b)?),
        }
    }

    /// Combine the monotone extrema over both measured shapes.
    fn beta(self, x: &RealSet, y: &RealSet, p: usize) -> Result<SetImage, RealError> {
        if !(1..=80).contains(&p) {
            return Err(RealError::Limit);
        }
        if matches!(x, RealSet::Empty) || matches!(y, RealSet::Empty) {
            return Ok(SetImage::Empty);
        }
        if !positive(x) || !positive(y) {
            return Ok(SetImage::Undefined);
        }
        let out = Context::new(p).map_err(|_| RealError::Limit)?;
        let work = Context::new(p + 32).map_err(|_| RealError::Limit)?;
        let full = !x.contains_zero() && !y.contains_zero();
        let (a, b) = ends(x, full, work)?;
        let (c, d) = ends(y, full, work)?;
        // B decreases in both positive shapes. A zero contact
        // supplies a divergent limit for the upper end.
        let low = self.beta_point(&b, &d, out)?;
        let (Some(a), Some(c)) = (a, c) else {
            return Ok(SetImage::Partial(PartialRange::AtLeast(
                low.into_bounds().0,
            )));
        };
        if a == b && c == d {
            return Ok(SetImage::Defined(low));
        }
        let high = self.beta_point(&a, &c, out)?;
        Ok(SetImage::Defined(Bounds::new(
            low.into_bounds().0,
            high.into_bounds().1,
        )?))
    }
}

impl RealSet {
    /// Enclose the complete Euler beta function B(x,y) over independent
    /// positive values of this measurement and `other`. Contact with
    /// zero on either axis and some valid inputs gives a ray unbounded
    /// above. The domain restriction is x > 0 and y > 0.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ONE, Decimal::from(4))?);
    /// let one = RealSet::from(Bounds::singleton(Decimal::ONE)?);
    /// let y = Bounds::new(Decimal::new(25, 2), Decimal::ONE)?;
    /// assert_eq!(x.beta_at(&one, 2)?, SetImage::Defined(y));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Supports 1 through 80 digits and positive shapes up to 10⁶.
    /// Excessive work, unrepresentable results or loss of a required
    /// positive endpoint give [`RealError::Limit`]. Arithmetic errors
    /// propagate. Cancellation near B = 1 can widen the enclosure.
    pub fn beta_at(&self, other: &Self, precision: usize) -> Result<SetImage, RealError> {
        checked(Scale::Natural.beta(self, other, precision))
    }

    /// Enclose ln B(x,y) directly without forming the beta value.
    ///
    /// # Errors
    ///
    /// The same positive domain and work limits apply as for [`Self::beta_at`].
    pub fn ln_beta_at(&self, other: &Self, precision: usize) -> Result<SetImage, RealError> {
        checked(Scale::Log.beta(self, other, precision))
    }
}
