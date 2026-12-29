//! Measured Riemann zeta on nonnegative arguments on either side of one.

use crate::{
    Ball, Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Keep tiny distances from the pole when projecting a nontrivial ball.
/// The cap bounds alignment work even across a large exponent gap.
const PROJECTION: usize = Context::MAX_PRECISION;

/// Project the original components afresh when cancellation in s−1
/// would leave fewer than eight guard digits beside the pole.
fn project(ball: &Ball<Decimal>, precision: usize, pole: bool) -> Result<Bounds, RealError> {
    if ball.is_singleton() {
        return Ok(Bounds::singleton(ball.center().clone())?);
    }
    let mut digits = precision + 16;
    loop {
        let mut work = Context::new(digits).map_err(|_| RealError::Limit)?;
        let x = ball.interval_with(&mut work)?;
        if digits == PROJECTION || !work.status().contains(Status::INEXACT) {
            return Ok(x);
        }
        let mut near = |s: &Decimal| {
            if *s == Decimal::ONE {
                return !pole;
            }
            if *s < Decimal::new(5, 1) || *s > Decimal::from(2) {
                return false;
            }
            let gap = work.sub(s, &Decimal::ONE);
            gap.adjusted() + (digits as i64) < precision as i64 + 8
        };
        let (lo, hi) = x.as_bounds();
        if !near(lo) && !near(hi) {
            return Ok(x);
        }
        digits = (2 * digits).min(PROJECTION);
    }
}

/// Directed scalar evaluation at an argument distinct from one.
fn endpoint(s: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let y = cx.zeta(s);
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !y.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// On [0,1) the positive eta numerator increases and 2^(1−s)−1
/// decreases, so their negative ratio decreases. Above one every
/// nonconstant Dirichlet term decreases. Use the original pole test.
fn image(x: &Bounds, pole: bool, out: Context) -> Result<SetImage, RealError> {
    let (lo, hi) = x.as_bounds();
    let down = out.with_rounding(Rounding::Floor);
    let up = out.with_rounding(Rounding::Ceiling);
    if !pole {
        if *lo <= Decimal::ONE && *hi >= Decimal::ONE {
            return Err(RealError::Unresolved);
        }
        let lower = endpoint(hi, down)?;
        let upper = endpoint(lo, up)?;
        return Ok(SetImage::Defined(Bounds::new(lower, upper)?));
    }
    // Outward rounding retains strict inequalities against the exactly
    // representable value one. Only evaluate the sides actually present.
    let partial = match (*lo < Decimal::ONE, *hi > Decimal::ONE) {
        (false, false) => return Ok(SetImage::Undefined),
        (true, false) => PartialRange::AtMost(endpoint(lo, up)?),
        (false, true) => PartialRange::AtLeast(endpoint(hi, down)?),
        (true, true) => PartialRange::Split {
            left_upper: endpoint(lo, up)?,
            right_lower: endpoint(hi, down)?,
        },
    };
    Ok(SetImage::Partial(partial))
}

impl RealSet {
    /// Enclose Riemann zeta ζ(s) for a nonnegative measurement. The pole
    /// at one is excluded. If the input meets it, the remaining image
    /// has one or two unbounded rays, or is undefined for {1} alone.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::from(2))?);
    /// let expected = PartialRange::Split {
    ///     left_upper: Decimal::new(-5, 1),
    ///     right_lower: Decimal::new(1644934, 6),
    /// };
    /// assert_eq!(x.zeta_at(7)?, SetImage::Partial(expected));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Negative inputs, unsupported precision or a
    /// scalar rounding refusal give [`RealError::Limit`]. If projection
    /// at maximum precision alone introduces the pole into a nonsingleton ball,
    /// returns [`RealError::Unresolved`]. Arithmetic failures propagate.
    pub fn zeta_at(&self, precision: usize) -> Result<SetImage, RealError> {
        if !(1..=Context::MAX_PRECISION).contains(&precision) {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        match self {
            Self::Empty => Ok(SetImage::Empty),
            Self::Interval(x) => {
                if *x.as_bounds().0 < Decimal::ZERO {
                    return Err(RealError::Limit);
                }
                image(x, x.contains(Decimal::ONE), out)
            }
            Self::Ball(ball) => {
                if ball.center() < ball.radius() {
                    return Err(RealError::Limit);
                }
                let pole = ball.contains(&Decimal::ONE);
                let x = project(ball, precision, pole)?;
                image(&x, pole, out)
            }
        }
    }
}
