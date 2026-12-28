//! Standard Cauchy probabilities over real measurements.

use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series},
};

mod inverse;

/// The probability at the center.
const HALF: Decimal = Decimal::new(5, 1);
/// The smaller probability at magnitude one.
const QUARTER: Decimal = Decimal::new(25, 2);

/// Bound the smaller probability at x = |t|. All three arctangent
/// arguments have magnitude at most one half. In the far tail, divide
/// before rounding x so even an exceptionally large input can be used.
fn small_tail(
    x: Decimal,
    pi: &mut Option<Bounds>,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<Bounds, RealError> {
    if x.is_zero() {
        return Ok(Bounds::singleton(HALF)?);
    }
    if x == Decimal::ONE {
        return Ok(Bounds::singleton(QUARTER)?);
    }
    let one = Bounds::singleton(Decimal::ONE)?;
    let (arg, offset) = if x >= Decimal::from(2) {
        (one.div_with(&Bounds::singleton(x)?, cx)?, None)
    } else if x <= HALF {
        (Bounds::singleton(x)?.round_with(cx)?, Some(HALF))
    } else {
        let t = Bounds::singleton(x)?;
        let difference = t.sub_with(&one, cx)?;
        let total = t.add_with(&one, cx)?;
        (difference.div_with(&total, cx)?, Some(QUARTER))
    };
    let pi = match pi {
        Some(value) => value,
        None => pi.insert(series::pi(cx, meter)?),
    };
    if pi.as_bounds().0 <= &Decimal::ZERO {
        return Err(RealError::Unresolved);
    }
    let ratio = series::odd_series(&arg, true, cx, meter)?.div_with(pi, cx)?;
    let q = match offset {
        Some(value) => Bounds::singleton(value)?.sub_with(&ratio, cx)?,
        None => ratio,
    };
    q.intersection(Bounds::new(Decimal::ZERO, HALF)?)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))
}

/// Reflect the input to the positive half-line. Only the larger
/// probability ever requires a complement.
fn endpoint(
    t: &Decimal,
    upper: bool,
    pi: &mut Option<Bounds>,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<Bounds, RealError> {
    let q = small_tail(t.abs(), pi, cx, meter)?;
    if upper ^ t.is_sign_negative() {
        Ok(q)
    } else {
        Ok(Bounds::singleton(Decimal::ONE)?.sub_with(&q, cx)?)
    }
}

impl RealSet {
    /// Enclose the standard Cauchy cumulative probability Pr(X ≤ x).
    /// The entire real line is in the domain.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let range = Bounds::new(Decimal::new(25, 2), Decimal::new(75, 2))?;
    /// assert_eq!(x.cauchy_cdf_at(8)?, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Precision outside 1 through 4,096 significant digits gives
    /// [`RealError::Limit`]. Measurement arithmetic and series limits
    /// propagate. The bounds need not be adjacent.
    pub fn cauchy_cdf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.cauchy_probability(precision, false)
    }

    /// Enclose the decreasing standard Cauchy survival probability
    /// Pr(X > x). Use the reciprocal identity for x ≥ 2.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::cauchy_cdf_at`].
    pub fn cauchy_sf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.cauchy_probability(precision, true)
    }

    /// Round the measured endpoints in opposite directions for the two
    /// tails. Both endpoint evaluations share a single enclosure of π.
    fn cauchy_probability(&self, precision: usize, upper: bool) -> Result<SetImage, RealError> {
        if !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        // The odd series tests the first omitted term against an
        // absolute tolerance. Allow extra digits for relative accuracy
        // when this term is cubic in a small reciprocal.
        let work = precision + precision.div_ceil(2) + 16;
        let mut cx = Context::new(work).map_err(|_| RealError::Limit)?;
        let x = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => x.clone(),
            Self::Ball(b) if b.radius().is_zero() => Bounds::singleton(b.center().clone())?,
            Self::Ball(b) => b.interval_with(&mut cx)?,
        };
        let (lo, hi) = x.as_bounds();
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        // At most two odd series for π and one per endpoint.
        let mut limits = Limits::new(work);
        limits.max_terms = 4 * (4 * work + 9);
        let mut meter = Meter::new(limits);
        let mut pi = None;
        let lower = endpoint(left, upper, &mut pi, &mut cx, &mut meter)?;
        let result = if left == right {
            lower
        } else {
            let higher = endpoint(right, upper, &mut pi, &mut cx, &mut meter)?;
            Bounds::new(lower.into_bounds().0, higher.into_bounds().1)?
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(result.round_with(&mut out)?))
    }
}
