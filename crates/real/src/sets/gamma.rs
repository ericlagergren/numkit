//! Regularized gamma probabilities at positive integer shapes.

use numkit::{Context, Decimal, Rounding, Status};

use crate::{Bounds, PartialRange, RealError, RealSet, SetImage};

mod inverse;

/// Sum x^j/j! for 0 ≤ j < n by Horner's rule.
fn finite(n: u32, x: &Decimal, cx: &mut Context) -> Decimal {
    let mut sum = Decimal::ONE;
    for j in (1..n).rev() {
        let product = cx.mul(&sum, x);
        let term = cx.div(&product, &Decimal::from(j));
        sum = cx.add(&Decimal::ONE, &term);
    }
    sum
}

/// Sum x^j/j! for j ≥ n with x ≤ n. Once j ≥ 2n the omitted
/// terms starting at j sum to at most twice the first omitted term.
/// The early exit only controls width, never validity.
fn series(n: u32, x: &Decimal, cx: &mut Context) -> Decimal {
    let mut term = Decimal::ONE;
    let mut sum = Decimal::ZERO;
    let limit = 2 * n + 4 * cx.precision() as u32;
    for j in 1..=limit {
        let product = cx.mul(&term, x);
        term = cx.div(&product, &Decimal::from(j));
        if j < n {
            continue;
        }
        if j >= 2 * n {
            let small = term.adjusted() < sum.adjusted() - cx.precision() as i64;
            if small || j == limit || cx.status().contains(Status::UNDERFLOW) {
                if cx.rounding == Rounding::Ceiling {
                    let remainder = cx.mul(&term, &Decimal::from(2));
                    sum = cx.add(&sum, &remainder);
                }
                break;
            }
        }
        sum = cx.add(&sum, &term);
    }
    sum
}

/// Evaluate one directed endpoint. Beyond 10^19 the bound
/// Q ≤ 2^(n−1) exp(−x/2) is below the smallest positive working decimal.
fn endpoint(
    n: u32,
    x: &Decimal,
    upper: bool,
    mut cx: Context,
    places: usize,
) -> Result<Decimal, RealError> {
    let direction = cx.rounding;
    if x.is_zero() {
        return Ok(if upper { Decimal::ONE } else { Decimal::ZERO });
    }
    if x.adjusted() >= 19 {
        return Ok(match (upper, direction == Rounding::Ceiling) {
            (true, false) => Decimal::ZERO,
            (true, true) => cx.next_plus(&Decimal::ZERO),
            (false, false) => cx.next_minus(&Decimal::ONE),
            (false, true) => Decimal::ONE,
        });
    }
    // P is not a small tail above the shape. Subtract the opposite
    // directed bound on Q from one, rounding in the requested direction.
    let subtract = !upper && *x > Decimal::from(n);
    if subtract {
        cx.rounding = if direction == Rounding::Floor {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        };
    }
    let weight = cx.exp_certified_with_limit(&(-x), places);
    if !weight.is_finite() {
        return Err(RealError::Limit);
    }
    let factor = if upper || subtract {
        finite(n, x, &mut cx)
    } else {
        series(n, x, &mut cx)
    };
    let mut value = cx.mul(&weight, &factor);
    if value > Decimal::ONE {
        value = Decimal::ONE;
    }
    if subtract {
        cx.rounding = direction;
        value = cx.sub(&Decimal::ONE, &value);
    }
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !value.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(value.with_sign(false))
}

impl RealSet {
    /// Enclose the lower regularized gamma probability P(n, x) on the
    /// nonnegative part of the original measurement. For x ≤ n a positive
    /// series with a geometric remainder preserves small probabilities.
    /// The bounds need not be adjacent on the requested grid.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit_real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let zero = Bounds::singleton(Decimal::ZERO)?;
    /// assert_eq!(x.gamma_p_at(2, 16)?, SetImage::Defined(zero));
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Shape zero gives [`RealError::Domain`]. Requires n ≤ 64 and
    /// 1 through 4,096 significant digits. Exponential certification
    /// or precision limits give [`RealError::Limit`]. Endpoint arithmetic
    /// errors propagate.
    pub fn gamma_p_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_tail(n, precision, false)
    }

    /// Enclose the decreasing upper regularized gamma probability Q(n, x)
    /// using a finite positive sum and [`Context::exp_certified_with_limit`].
    /// For x ≥ 10¹⁹ the result uses a subnormal upper bound.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::gamma_p_at`].
    pub fn gamma_q_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_tail(n, precision, true)
    }

    /// Decide coverage on the original measurement. P increases and Q
    /// decreases, including on the two sides of the series cutoff.
    fn gamma_tail(&self, n: u32, precision: usize, upper: bool) -> Result<SetImage, RealError> {
        if n == 0 {
            return Err(RealError::Domain);
        }
        if n > 64 || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let partial = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => *i.as_bounds().0 < Decimal::ZERO,
            Self::Ball(b) => b.center() < b.radius(),
        };
        if partial && !self.contains_zero() {
            return Ok(SetImage::Undefined);
        }
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (mut lo, hi) = x.into_bounds();
        if partial {
            lo = Decimal::ZERO;
        }
        work.clear_status();
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        let floor = work.with_rounding(Rounding::Floor);
        let ceiling = work.with_rounding(Rounding::Ceiling);
        let low = endpoint(n, &left, upper, floor, 100_000)?;
        let high = endpoint(n, &right, upper, ceiling, 100_000)?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = Bounds::new(low, high)?.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
