//! Beta probabilities with full real support for the measured argument.

use super::{
    Endpoint, coordinates,
    fisher::{odd::Law, point},
    tail,
};
use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

mod density;

/// Compare the original shape to exact half steps, without rounding
/// a nearly integral value or expanding a remote decimal exponent.
fn twice(x: &Decimal) -> Result<u32, RealError> {
    let (mut lo, mut hi) = (1u32, 129u32);
    while lo <= hi {
        let mid = lo.midpoint(hi);
        let shape = Decimal::new(5 * i128::from(mid), 1);
        if *x == shape {
            return Ok(mid);
        }
        if *x < shape {
            hi = mid - 1;
        } else {
            lo = mid + 1;
        }
    }
    Err(RealError::Limit)
}

/// Validate both shapes and the precision for the selected path.
fn shapes(a: &Decimal, b: &Decimal, p: usize) -> Result<(u32, u32), RealError> {
    if [a, b]
        .iter()
        .any(|x| !x.is_finite() || **x <= Decimal::ZERO)
    {
        return Err(RealError::Domain);
    }
    let (i, j) = (twice(a)?, twice(b)?);
    let integer = i.is_multiple_of(2) && j.is_multiple_of(2);
    let limit = if integer { 4096 } else { 256 };
    if i + j > 130 || !(1..=limit).contains(&p) {
        return Err(RealError::Limit);
    }
    Ok((i, j))
}

/// Keep a single decimal unchanged until the square root, including
/// offsets at one. Near zero, form the complement by interval subtraction
/// to avoid a long alignment of one and two tiny ball coordinates.
fn project(at: &Endpoint, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
    let (c, r) = at;
    if c.is_zero() || r.is_zero() {
        let x = Bounds::singleton(if c.is_zero() { r } else { c }.clone())?;
        let y = point(1)?.sub_with(&x, cx)?;
        return Ok((x, y));
    }
    if *c == Decimal::ONE || *r == Decimal::ONE {
        let y = Bounds::singleton(if *c == Decimal::ONE { -r } else { -c })?;
        return Ok((point(1)?.sub_with(&y, cx)?, y));
    }
    let x = Bounds::singleton(c.clone())?.add_with(&Bounds::singleton(r.clone())?, cx)?;
    let y = if *x.as_bounds().1 <= Decimal::new(5, 1) {
        point(1)?.sub_with(&x, cx)?
    } else {
        let (_, lo) = coordinates(at, &mut cx.with_rounding(Rounding::Floor))?;
        let (_, hi) = coordinates(at, &mut cx.with_rounding(Rounding::Ceiling))?;
        Bounds::new(lo, hi)?
    };
    Ok((x, y))
}

/// A projected endpoint touching zero is insufficient to prove contact.
fn pair(at: &Endpoint, mut digits: usize) -> Result<(Bounds, Bounds), RealError> {
    loop {
        let mut cx = Context::new(digits).map_err(|_| RealError::Limit)?;
        let (x, y) = project(at, &mut cx)?;
        if [&x, &y]
            .iter()
            .all(|z| !z.contains_zero() || z.is_singleton())
        {
            return Ok((x, y));
        }
        if digits == 8192 {
            return Err(RealError::Unresolved);
        }
        digits = (2 * digits).min(8192);
    }
}

mod quantiles;

impl RealSet {
    /// Enclose the beta CDF Pr(X ≤ x) for a measured x. The result is
    /// zero up to x = 0 and one from x = 1. Crossing either endpoint
    /// still gives a fully defined image.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::new(5, 1))?);
    /// let a = Decimal::new(5, 1);
    /// let range = Bounds::new(Decimal::ZERO, a.clone())?;
    /// assert_eq!(x.beta_cdf_at(&a, &a, 12)?, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonfinite or nonpositive shapes give [`RealError::Domain`]. Require
    /// exact multiples of 1/2 with a + b ≤ 65 and 1 through 4,096 digits
    /// for two integers or 1 through 256 otherwise. Other positive shapes
    /// or precision give [`RealError::Limit`]. On the half-step path an
    /// unresolved coordinate at 8,192 projection digits or an unproved
    /// series bound gives [`RealError::Unresolved`]. Arithmetic limits
    /// including the decimal sum span for ball endpoints propagate.
    pub fn beta_cdf_at(
        &self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.beta_probability(a, b, precision, false)
    }

    /// Enclose strict beta survival Pr(X > x). Evaluate tiny tails
    /// directly, exchanging shapes and endpoint order as needed.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::beta_cdf_at`].
    pub fn beta_sf_at(
        &self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.beta_probability(a, b, precision, true)
    }

    /// Enclose one tail on the clipped range of measured inputs.
    fn beta_probability(
        &self,
        a: &Decimal,
        b: &Decimal,
        p: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        let (i, j) = shapes(a, b, p)?;
        let Some((lo, hi, _)) = self.probability_range()? else {
            let below = match self {
                Self::Empty => return Ok(SetImage::Empty),
                Self::Interval(x) => *x.as_bounds().1 < Decimal::ZERO,
                Self::Ball(x) => *x.center() < Decimal::ZERO,
            };
            return Ok(SetImage::Defined(point(u32::from(below == upper))?));
        };
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        let range = if i.is_multiple_of(2) && j.is_multiple_of(2) {
            let cx = Context::new(p + 16).map_err(|_| RealError::Limit)?;
            let (a, b) = (i / 2, j / 2);
            let lower = tail(&left, a, b, upper, cx.with_rounding(Rounding::Floor))?;
            let higher = tail(&right, a, b, upper, cx.with_rounding(Rounding::Ceiling))?;
            Bounds::new(lower, higher)?
        } else {
            let mut cx = Context::new(p + 40).map_err(|_| RealError::Limit)?;
            let law = Law::new(i, j, &mut cx)?;
            let mut at = |endpoint: &Endpoint| -> Result<Bounds, RealError> {
                let (x, y) = pair(endpoint, cx.precision())?;
                if x.contains_zero() || y.contains_zero() {
                    return point(u32::from(x.contains_zero() == upper));
                }
                if i == j && x.is_singleton() && *x.as_bounds().0 == Decimal::new(5, 1) {
                    return Ok(x);
                }
                let s = x.sqrt_with(&mut cx)?;
                let t = y.sqrt_with(&mut cx)?;
                law.beta_tail(&s, &t, upper, &mut cx)
            };
            let l = at(&left)?;
            if left == right {
                l
            } else {
                Bounds::new(l.into_bounds().0, at(&right)?.into_bounds().1)?
            }
        };
        let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}
