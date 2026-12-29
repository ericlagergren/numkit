//! Measured real Airy functions, including extrema on negative arguments.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Require finite directed arithmetic or a successful scalar decision.
fn checked(x: Decimal, cx: Context) -> Result<Decimal, RealError> {
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !x.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(x)
}

/// Evaluate one side of the required point.
fn side(x: &Decimal, bi: bool, mut cx: Context) -> Result<Decimal, RealError> {
    let y = if bi { cx.airy_bi(x) } else { cx.airy_ai(x) };
    checked(y, cx)
}

/// Directed point enclosure.
fn point(x: &Decimal, bi: bool, out: Context) -> Result<Bounds, RealError> {
    Ok(Bounds::new(
        side(x, bi, out.with_rounding(Rounding::Floor))?,
        side(x, bi, out.with_rounding(Rounding::Ceiling))?,
    )?)
}

/// DLMF 9.11.4 gives an increasing envelope M = sqrt(Ai² + Bi²).
/// Bound M(b) using both scalar functions. If the auxiliary evaluation
/// fails, the independent M(0) < 1 bound remains valid for b ≤ 0.
fn envelope(b: &Decimal, bi: bool, y: &Bounds, out: Context, mut up: Context) -> Option<Decimal> {
    let other = point(b, !bi, out).ok()?;
    let s = y.square_with(&mut up).ok()?;
    let t = other.square_with(&mut up).ok()?;
    let sum = checked(up.add(s.as_bounds().1, t.as_bounds().1), up).ok()?;
    checked(up.sqrt_round(&sum, Rounding::Ceiling), up).ok()
}

/// For a < b ≤ 0, the linear interpolation error is at most
/// q sup |y|, where q = (−a)(b−a)²/8 since y'' = xy. The endpoint
/// hull first bounds the whole chord and then supplies a local cap.
fn negative(a: &Decimal, b: &Decimal, bi: bool, mut out: Context) -> Result<Bounds, RealError> {
    let left = point(a, bi, out)?;
    let right = point(b, bi, out)?;
    let (lo, hi) = left.hull(right.clone()).into_bounds();
    let work = Context::new(out.precision() + 16).map_err(|_| RealError::Limit)?;
    let mut up = work.with_rounding(Rounding::Ceiling);
    let mut down = work.with_rounding(Rounding::Floor);
    let width = checked(up.sub(b, a), up)?;
    let square = checked(up.mul(&width, &width), up)?;
    let product = checked(up.mul(&(-a), &square), up)?;
    let q = checked(up.div(&product, &Decimal::from(8)), up)?;
    let mut cap = Decimal::ONE;
    if q < Decimal::ONE {
        // sup |y| ≤ max(|y(a)|, |y(b)|) + q sup |y|.
        let largest = if -&lo > hi { -&lo } else { hi.clone() };
        let gap = checked(down.sub(&Decimal::ONE, &q), down)?;
        let local = checked(up.div(&largest, &gap), up)?;
        if local < cap {
            cap = local;
        }
    }
    // Avoid the second function when the local estimate already
    // controls the interpolation error on a short interval.
    if q >= Decimal::new(25, 2)
        && let Some(bound) = envelope(b, bi, &right, out, up)
        && bound < cap
    {
        cap = bound;
    }
    let error = checked(up.mul(&q, &cap), up)?;
    let mut lower = checked(down.sub(&lo, &error), down)?;
    let mut upper = checked(up.add(&hi, &error), up)?;
    // A positive solution is concave here, a negative one convex.
    if lower > Decimal::ZERO {
        lower = lo;
    } else if upper < Decimal::ZERO {
        upper = hi;
    }
    if lower < -&cap {
        lower = -&cap;
    }
    if upper > cap {
        upper = cap;
    }
    Ok(Bounds::new(lower, upper)?.round_with(&mut out)?)
}

/// Both solutions are positive for x ≥ 0. Ai decreases and Bi increases.
fn positive(a: &Decimal, b: &Decimal, bi: bool, out: Context) -> Result<Bounds, RealError> {
    let (min, max) = if bi { (a, b) } else { (b, a) };
    Ok(Bounds::new(
        side(min, bi, out.with_rounding(Rounding::Floor))?,
        side(max, bi, out.with_rounding(Rounding::Ceiling))?,
    )?)
}

/// Split at zero before applying either argument.
fn image(a: &Decimal, b: &Decimal, bi: bool, out: Context) -> Result<SetImage, RealError> {
    if *a < Decimal::from(-32) || *b > Decimal::from(32) {
        return Err(RealError::Limit);
    }
    let y = if a == b {
        point(a, bi, out)?
    } else if *a >= Decimal::ZERO {
        positive(a, b, bi, out)?
    } else if *b <= Decimal::ZERO {
        negative(a, b, bi, out)?
    } else {
        let left = negative(a, &Decimal::ZERO, bi, out)?;
        left.hull(positive(&Decimal::ZERO, b, bi, out)?)
    };
    Ok(SetImage::Defined(y))
}

impl RealSet {
    /// Enclose the real Airy function Ai on a measurement. For negative
    /// arguments a bound on the interpolation error covers interior extrema.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let y = Bounds::new(Decimal::new(13529, 5), Decimal::new(35503, 5))?;
    /// assert_eq!(x.airy_ai_at(5)?, SetImage::Defined(y));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 512 output digits and inputs in [−32, 32].
    /// Unsupported work or a required scalar rounding refusal gives
    /// [`RealError::Limit`]. Arithmetic errors propagate.
    pub fn airy_ai_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.airy_image(false, precision)
    }

    /// Enclose the real Airy function Bi on a measurement. It increases
    /// on nonnegative inputs and oscillates on negative inputs.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::airy_ai_at`] apply.
    pub fn airy_bi_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.airy_image(true, precision)
    }

    /// Keep exact endpoints and protect small radii near a root.
    fn airy_image(&self, bi: bool, p: usize) -> Result<SetImage, RealError> {
        if !(1..=512).contains(&p) {
            return Err(RealError::Limit);
        }
        let out = Context::new(p).map_err(|_| RealError::Limit)?;
        match self {
            Self::Empty => Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (a, b) = i.as_bounds();
                image(a, b, bi, out)
            }
            Self::Ball(ball) => {
                let (c, r) = (ball.center(), ball.radius());
                if r.is_zero() {
                    return image(c, c, bi, out);
                }
                if c.abs() > Decimal::from(32) || *r > Decimal::from(32) {
                    return Err(RealError::Limit);
                }
                let extra = if c.is_zero() {
                    0
                } else {
                    (c.adjusted() - r.adjusted()).clamp(0, 1024) as usize
                };
                let mut work =
                    Context::new((p + 24 + extra).min(1024)).map_err(|_| RealError::Limit)?;
                let (a, b) = ball.interval_with(&mut work)?.into_bounds();
                image(&a, &b, bi, out)
            }
        }
    }
}
