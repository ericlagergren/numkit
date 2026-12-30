//! Directed hypergeometric limit functions on measured intervals and balls.

mod bessel;

use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

mod pfq;

/// Common argument bound for nonterminating series with p = q + 1.
const THREE_QUARTERS: Decimal = Decimal::new(75, 2);

/// For j ≥ 96, the majorant is at most binomial(j+15,15)^4 (3/4)^j.
/// Here places ≤ 288, so j ≤ 4122 and the binomial factor is below
/// 10^169. Each nine powers cost less than 1/10. Leave one extra
/// decimal place for the upward rounding of the term recurrence.
const fn series_steps(places: usize) -> u32 {
    9 * (places as u32 + 170)
}

/// Magnitude ceiling for the entire outward argument.
const LIMIT: Decimal = Decimal::new(64, 0);

/// Check the original measurement before rounding possibly enormous
/// endpoints, then check the entire outward argument before evaluation.
fn argument(x: &RealSet, limit: &Decimal, cx: &mut Context) -> Result<Option<Bounds>, RealError> {
    let lower = -limit;
    let outside = match x {
        RealSet::Empty => return Ok(None),
        RealSet::Interval(i) => *i.as_bounds().0 < lower || i.as_bounds().1 > limit,
        RealSet::Ball(b) => *b.center() < lower || b.center() > limit || b.radius() > limit,
    };
    if outside {
        return Err(RealError::Limit);
    }
    let Some(range) = x.bounds(cx)? else {
        return Ok(None);
    };
    let (lo, hi) = range.as_bounds();
    if *lo < lower || hi > limit {
        return Err(RealError::Limit);
    }
    Ok(Some(range))
}

/// The largest product is 257 × (i32::MAX + 256), well within u64.
const fn divisor(j: u64, b: u64) -> u64 {
    j * (b + j - 1)
}

/// Bound the first omitted term at the largest absolute input. Once the
/// next term ratio is at most one half, every subsequent ratio is too.
fn truncate(b: u64, r: &Decimal, work: &Context) -> Result<(u64, Decimal), RealError> {
    let mut up = work.with_rounding(Rounding::Ceiling);
    let target = Decimal::new(1, work.precision() as i32 - 8);
    let mut term = Decimal::ONE;
    for j in 1..=256 {
        let product = up.mul(&term, r);
        term = up.div(&product, &Decimal::from(divisor(j, b)));
        if !term.is_finite() {
            return Err(RealError::Limit);
        }
        if divisor(j + 1, b) >= 128 && term <= target {
            return Ok((j, up.mul(&term, &Decimal::from(2))));
        }
    }
    Err(RealError::Limit)
}

mod gauss;

/// Horner evaluation on a single side of zero. The normalized cosine
/// integral gives |₀F₁(; b; −t)| ≤ 1 for t ≥ 0, including at b = 1.
fn side(x: &Bounds, b: u64, work: &mut Context) -> Result<Bounds, RealError> {
    let (lo, hi) = x.as_bounds();
    let negative = *hi <= Decimal::ZERO;
    let r = if negative { lo.abs() } else { hi.clone() };
    let one = Bounds::singleton(Decimal::ONE)?;
    if r.is_zero() {
        return Ok(one);
    }
    let (first, error) = truncate(b, &r, work)?;
    let mut sum = one.clone();
    for j in (1..first).rev() {
        let d = Bounds::singleton(Decimal::from(divisor(j, b)))?;
        let coefficient = sum.div_with(&d, work)?;
        sum = coefficient.mul_add_with(x, &one, work)?;
    }
    let remainder = Bounds::new(-&error, error)?;
    let range = sum.add_with(&remainder, work)?;
    if negative {
        let unit = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
        return range.intersection(unit).ok_or(RealError::Unresolved);
    }
    let (lo, hi) = range.into_bounds();
    let lower = if lo < Decimal::ONE { Decimal::ONE } else { lo };
    Ok(Bounds::new(lower, hi)?)
}

mod kummer;

impl RealSet {
    /// Enclose the hypergeometric limit function ₀F₁(; b; x) at positive
    /// integer b. The series is enclosed over the whole interval or ball.
    /// Measurements crossing zero are split before evaluation. The result
    /// can be wider than the exact image, especially near oscillations.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let one = Bounds::singleton(Decimal::ONE)?;
    /// assert_eq!(x.hyp0f1_at(1, 16)?, SetImage::Defined(one));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive b gives [`RealError::Domain`]. Requires 1 through
    /// 256 significant digits, |x| ≤ 64 and at most 256 terms per
    /// side. Exceeding these budgets gives [`RealError::Limit`].
    /// Decimal arithmetic failures propagate.
    pub fn hyp0f1_at(&self, b: i32, precision: usize) -> Result<SetImage, RealError> {
        if b <= 0 {
            return Err(RealError::Domain);
        }
        if !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let b = b as u64;
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let Some(x) = argument(self, &LIMIT, &mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        let range = if *lo < Decimal::ZERO && *hi > Decimal::ZERO {
            let left = Bounds::new(lo.clone(), Decimal::ZERO)?;
            let right = Bounds::new(Decimal::ZERO, hi.clone())?;
            let negative = side(&left, b, &mut work)?;
            negative.hull(side(&right, b, &mut work)?)
        } else {
            side(&x, b, &mut work)?
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}
