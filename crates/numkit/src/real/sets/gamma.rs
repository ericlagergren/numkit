//! Regularized gamma probabilities at integer and half-integer shapes.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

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
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let zero = Bounds::singleton(Decimal::ZERO)?;
    /// assert_eq!(x.gamma_p_at(2, 16)?, SetImage::Defined(zero));
    /// # Ok::<(), numkit::real::RealError>(())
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
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let (x, partial) = match self.gamma_input(&mut work)? {
            SetImage::Defined(x) => (x, false),
            SetImage::Partial(PartialRange::Bounded(x)) => (x, true),
            other => return Ok(other),
        };
        let (lo, hi) = x.into_bounds();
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

mod mass;

impl RealSet {
    /// Enclose Pr(X ≤ k) for a Poisson count X with a measured mean.
    /// This probability decreases with the mean. Evaluate the upper
    /// gamma probability Q(k + 1, λ) on the nonnegative part of the input.
    ///
    /// # Errors
    ///
    /// Counts above 63 or precisions outside 1 through 4,096 give
    /// [`RealError::Limit`]. The work and arithmetic limits of
    /// [`Self::gamma_q_at`] also apply.
    pub fn poisson_cdf_at(&self, k: u32, precision: usize) -> Result<SetImage, RealError> {
        if k > 63 {
            return Err(RealError::Limit);
        }
        self.gamma_q_at(k + 1, precision)
    }

    /// Enclose the strict survival probability Pr(X > k) directly as
    /// P(k + 1, λ). It increases with the nonnegative measured mean.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let rate = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let zero = Bounds::singleton(Decimal::ZERO)?;
    /// assert_eq!(rate.poisson_sf_at(0, 16)?, SetImage::Defined(zero));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The same count and precision limits apply as for [`Self::poisson_cdf_at`].
    /// Arithmetic and certification failures propagate from [`Self::gamma_p_at`].
    pub fn poisson_sf_at(&self, k: u32, precision: usize) -> Result<SetImage, RealError> {
        if k > 63 {
            return Err(RealError::Limit);
        }
        self.gamma_p_at(k + 1, precision)
    }
}

impl RealSet {
    /// Restrict the original measurement to nonnegative arguments.
    /// The only partial image returned here is a bounded interval.
    fn gamma_input(&self, work: &mut Context) -> Result<SetImage, RealError> {
        // Clip before rounding. An invalid negative endpoint can overflow
        // even though every admissible input fits the working context.
        let (x, partial) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) if *i.as_bounds().0 < Decimal::ZERO => {
                if !i.contains_zero() {
                    return Ok(SetImage::Undefined);
                }
                let clipped = Bounds::new(Decimal::ZERO, i.as_bounds().1.clone())?;
                (clipped.round_with(work)?, true)
            }
            Self::Ball(b) if b.center() < b.radius() => {
                if !b.contains(&Decimal::ZERO) {
                    return Ok(SetImage::Undefined);
                }
                let mut up = work.with_rounding(Rounding::Ceiling);
                let hi = up.add(b.center(), b.radius());
                let failed = Status::OVERFLOW | Status::INSUFFICIENT_STORAGE;
                if !hi.is_finite() || up.status().intersects(failed) {
                    return Err(RealError::Arithmetic(crate::ConversionError::Range));
                }
                (Bounds::new(Decimal::ZERO, hi)?, true)
            }
            Self::Interval(i) => (i.round_with(work)?, false),
            Self::Ball(b) => (b.interval_with(work)?, false),
        };
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(x))
        } else {
            SetImage::Defined(x)
        })
    }
}

mod chi_square;
mod distribution;
mod half;
