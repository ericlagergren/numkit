//! Regularized incomplete beta probabilities and related distributions.

use crate::{
    Context, Decimal, DecimalSum, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

mod distribution;
mod inverse;

/// A clipped endpoint, represented as the exact sum of two decimals.
type Endpoint = (Decimal, Decimal);

/// One directed value at an endpoint, for either monotonicity.
type Evaluate = fn(&Endpoint, u32, u32, bool, Context) -> Result<Decimal, RealError>;

/// An ordinary interval endpoint needs no radius correction.
const fn point(x: Decimal) -> Endpoint {
    (x, Decimal::ZERO)
}

mod fisher;
mod pdf;
mod student;

/// For n ≤ 64 even the numerator before division fits in u128.
fn choose(n: u32, k: u32) -> u128 {
    let mut result = 1u128;
    for j in 1..=k.min(n - k) {
        result = result * u128::from(n + 1 - j) / u128::from(j);
    }
    result
}

/// Given an original ball meeting the closed unit interval, determine
/// whether it also contains points outside. When r ≤ c ≤ 1 and c + r ≥ 1,
/// c is at least 0.5, so 1 - c needs no long alignment across empty places.
fn extends(c: &Decimal, r: &Decimal, meets_one: bool) -> Result<bool, RealError> {
    if c < r || *c > Decimal::ONE {
        return Ok(true);
    }
    if !meets_one {
        return Ok(false);
    }
    let mut exact = Context::UNLIMITED;
    let gap = exact.sub(&Decimal::ONE, c);
    if !gap.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(r > &gap)
}

/// Round both coordinates of (x, 1 - x) in the same direction from
/// the original data. In particular do not subtract a rounded endpoint
/// from one. A ball can have a tiny nonzero distance from the boundary.
fn coordinates(at: &Endpoint, cx: &mut Context) -> Result<(Decimal, Decimal), RealError> {
    let (c, offset) = at;
    if offset.is_zero() {
        return Ok((cx.round(c), cx.sub(&Decimal::ONE, c)));
    }
    let mut complement = DecimalSum::new();
    complement.push(&Decimal::ONE)?;
    if !c.is_zero() {
        complement.push(&(-c))?;
    }
    complement.push(&(-offset))?;
    Ok((cx.add(c, offset), complement.finish_round(cx)))
}

/// Evaluate the lower tail, swapping both coordinates and shapes for
/// the upper tail. All products and sums are monotone in both nonnegative
/// coordinates, so one rounding direction suffices for an endpoint.
fn tail(
    endpoint: &Endpoint,
    a: u32,
    b: u32,
    upper: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    let (x, y) = coordinates(endpoint, &mut cx)?;
    probability(x, y, a, b, upper, cx)
}

/// Evaluate the positive polynomial on two independently directed
/// coordinates. The upper tail interchanges coordinates and shapes.
fn probability(
    x: Decimal,
    y: Decimal,
    a: u32,
    b: u32,
    upper: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    let (x, y, a, b) = if upper { (y, x, b, a) } else { (x, y, a, b) };
    if !x.is_finite() || !y.is_finite() {
        return Err(RealError::Limit);
    }
    let n = a + b - 1;
    let mut choose = 1u128;
    let mut power = Decimal::ONE;
    let mut sum = Decimal::ONE;
    // After step j the sum is Σ_{k=0}^j C(n,k) x^(j-k) y^k.
    // Even before division the integer product is at most 64 × 2^64.
    for j in 1..b {
        choose = choose * u128::from(n + 1 - j) / u128::from(j);
        power = cx.mul(&power, &y);
        let term = cx.mul(&Decimal::from(choose), &power);
        sum = cx.fma(&sum, &x, &term);
    }
    for _ in 0..a {
        sum = cx.mul(&sum, &x);
    }
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !sum.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    if sum.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if sum > Decimal::ONE {
        return Ok(Decimal::ONE);
    }
    Ok(sum)
}

/// Two clipped endpoints and whether the original input extends outside.
type ProbabilityRange = (Endpoint, Endpoint, bool);

impl RealSet {
    /// Exact intersection and coverage of the closed unit interval.
    /// This also handles constant probabilities outside the count support.
    fn probability_range(&self) -> Result<Option<ProbabilityRange>, RealError> {
        let result = match self {
            Self::Empty => return Ok(None),
            Self::Interval(x) => {
                let (l, h) = x.as_bounds();
                if *h < Decimal::ZERO || *l > Decimal::ONE {
                    return Ok(None);
                }
                let below = *l < Decimal::ZERO;
                let above = *h > Decimal::ONE;
                let lo = if below { Decimal::ZERO } else { l.clone() };
                let hi = if above { Decimal::ONE } else { h.clone() };
                (point(lo), point(hi), below || above)
            }
            Self::Ball(ball) => {
                let c = ball.center();
                let r = ball.radius();
                let zero = ball.contains(&Decimal::ZERO);
                let one = ball.contains(&Decimal::ONE);
                if (*c < Decimal::ZERO && !zero) || (*c > Decimal::ONE && !one) {
                    return Ok(None);
                }
                let lo = if zero {
                    point(Decimal::ZERO)
                } else {
                    (c.clone(), -r)
                };
                let hi = if one {
                    point(Decimal::ONE)
                } else {
                    (c.clone(), r.clone())
                };
                (lo, hi, extends(c, r, one)?)
            }
        };
        Ok(Some(result))
    }

    /// Distinguish no input from a nonempty set with no valid probability.
    const fn outside_unit(&self) -> SetImage {
        if matches!(self, Self::Empty) {
            SetImage::Empty
        } else {
            SetImage::Undefined
        }
    }
}

// Poisson inversion shares the measured probability coordinates above.
mod poisson;

impl RealSet {
    /// Enclose the increasing regularized incomplete beta function
    /// Iₓ(a,b) on the part of this measurement in [0, 1]. The shapes
    /// must be positive integers. Both endpoints use directed binomial
    /// sums. The bounds need not be adjacent on the requested grid.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// let probability = Bounds::singleton(Decimal::new(6875, 4))?;
    /// assert_eq!(x.regularized_beta_at(2, 3, 8)?, SetImage::Defined(probability));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A zero shape gives [`RealError::Domain`]. Requires a + b − 1 ≤ 64
    /// and 1 through 4,096 significant digits. Precision or arithmetic
    /// limits, including the [`DecimalSum`] span for ball endpoints, propagate.
    pub fn regularized_beta_at(
        &self,
        a: u32,
        b: u32,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.beta_image(a, b, precision, false, tail)
    }

    /// Enclose the decreasing upper tail 1 − Iₓ(a,b) directly. This
    /// preserves small tails even when the lower probability rounds to one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::regularized_beta_at`].
    pub fn regularized_beta_complement_at(
        &self,
        a: u32,
        b: u32,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.beta_image(a, b, precision, true, tail)
    }

    /// Clip the original measurement, then use monotonicity to choose
    /// the endpoint for each outward rounding direction.
    fn beta_image(
        &self,
        a: u32,
        b: u32,
        precision: usize,
        upper: bool,
        evaluate: Evaluate,
    ) -> Result<SetImage, RealError> {
        if a == 0 || b == 0 {
            return Err(RealError::Domain);
        }
        if a > 64 || b > 65 - a || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let Some((lo, hi, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        let lower = evaluate(&left, a, b, upper, work.with_rounding(Rounding::Floor))?;
        let higher = evaluate(&right, a, b, upper, work.with_rounding(Rounding::Ceiling))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = Bounds::new(lower, higher)?.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}

impl RealSet {
    /// Enclose Pr(X ≤ k) for n independent Bernoulli trials with a common
    /// success probability in this measurement. The CDF decreases as the
    /// success probability increases. Use the complementary beta tail
    /// directly for counts between zero and n−1.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// let half = Bounds::singleton(Decimal::new(5, 1))?;
    /// assert_eq!(p.binomial_cdf_at(3, 1, 16)?, SetImage::Defined(half));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// More than 64 trials or precision outside 1 through 4,096 digits
    /// gives [`RealError::Limit`]. Measurement arithmetic limits propagate
    /// as for [`Self::regularized_beta_at`].
    pub fn binomial_cdf_at(&self, n: u32, k: i64, precision: usize) -> Result<SetImage, RealError> {
        self.binomial_tail(n, k, precision, false)
    }

    /// Enclose the strict survival probability Pr(X > k). This uses
    /// the lower beta probability directly on the part of the original
    /// measurement in [0, 1], even when the CDF rounds to one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::binomial_cdf_at`].
    pub fn binomial_sf_at(&self, n: u32, k: i64, precision: usize) -> Result<SetImage, RealError> {
        self.binomial_tail(n, k, precision, true)
    }

    /// Check count support before narrowing k or incrementing it.
    fn binomial_tail(
        &self,
        n: u32,
        k: i64,
        precision: usize,
        survival: bool,
    ) -> Result<SetImage, RealError> {
        if n > 64 || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        if (0..i64::from(n)).contains(&k) {
            let k = k as u32;
            return if survival {
                self.regularized_beta_at(k + 1, n - k, precision)
            } else {
                self.regularized_beta_complement_at(k + 1, n - k, precision)
            };
        }
        let Some((_, _, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let value = if (k < 0) == survival {
            Decimal::ONE
        } else {
            Decimal::ZERO
        };
        let range = Bounds::singleton(value)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}

mod binomial;
mod density;
