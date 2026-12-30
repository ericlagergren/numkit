//! Directed arctangent on decimal intervals, rays and balls.

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Interval, Rounding, directed};
use crate::{Ball, ExtendedInterval, Status};

mod asin_acos;
mod polar;

/// Bounds for one real argument or result.
type Bounds = Interval<Decimal>;

/// Build a non-exact working context with `extra` guard digits, or
/// signal [`Status::INSUFFICIENT_STORAGE`] when limits are exceeded.
fn work_context(cx: &mut Context, extra: usize) -> Result<Context, ConversionError> {
    let Some(p) = cx
        .precision()
        .checked_add(extra)
        .filter(|&p| p <= Context::MAX_PRECISION && crate::coeff::fits(p as u64))
    else {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    };
    if cx.exact {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    }
    Ok(Context {
        p,
        ..Context::DEFAULT
    })
}

/// Enclose atan(t) by two consecutive partial sums. The rounded
/// argument, including both endpoints, must be in [0, 1/2].
fn series(t: Bounds, cx: &mut Context) -> Result<Bounds, ConversionError> {
    if t.lo < Decimal::ZERO || t.hi > Decimal::new(5, 1) {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    }
    let target = t.hi.adjusted().saturating_sub(cx.precision() as i64);
    let limit = 2 * cx.precision() + 2;
    let square = t.square_with(cx)?;
    let mut power = t.clone();
    let mut sum = t;
    let mut n = 1;
    loop {
        // Nonnegative factors require only the two matching corners.
        power.lo = directed(cx, Floor, |c| c.mul(&power.lo, &square.lo))?;
        power.hi = directed(cx, Ceiling, |c| c.mul(&power.hi, &square.hi))?;
        let divisor = Decimal::from(2 * n + 1);
        let upper = directed(cx, Ceiling, |c| c.div(&power.hi, &divisor))?;
        // Even if upward rounding stalls at the minimum subnormal,
        // the omitted term still bounds the tail with its known sign.
        let stop = n >= limit
            || upper.is_zero()
            || upper.adjusted() < target
            || upper.adjusted() < cx.exponents().0;
        let lower = if stop {
            Decimal::ZERO
        } else {
            directed(cx, Floor, |c| c.div(&power.lo, &divisor))?
        };
        let term = Bounds::new(lower, upper)?;
        sum = if n % 2 == 1 {
            sum.sub_with(&term, cx)?
        } else {
            sum.add_with(&term, cx)?
        };
        if stop {
            return Ok(sum);
        }
        n += 1;
    }
}

/// For t in [0, 1], tan(atan(t)/2) = t/(1 + sqrt(1+t²)).
/// The denominator is at least two, even rounded down.
fn unit(t: Bounds, cx: &mut Context) -> Result<Bounds, ConversionError> {
    if t.hi <= Decimal::new(5, 1) {
        return series(t, cx);
    }
    let one = Bounds::singleton(Decimal::ONE)?;
    let root = one.add_with(&t.square_with(cx)?, cx)?.sqrt_with(cx)?;
    let reduced = t.div_with(&one.add_with(&root, cx)?, cx)?;
    let half = series(reduced, cx)?;
    half.add_with(&half, cx)
}

/// Machin's identity in radians. Share the enclosure across endpoints.
fn half_pi(cx: &mut Context) -> Result<Bounds, ConversionError> {
    let one = Bounds::singleton(Decimal::ONE)?;
    let fifth = Bounds::singleton(Decimal::new(2, 1))?;
    let small = one.div_with(&Bounds::singleton(Decimal::from(239))?, cx)?;
    let a = series(fifth, cx)?;
    let b = series(small, cx)?;
    let main = a.mul_with(&Bounds::singleton(Decimal::from(8))?, cx)?;
    main.sub_with(&b.add_with(&b, cx)?, cx)
}

/// All endpoints in one image use the same working precision.
fn cached_half_pi<'a>(
    pi: &'a mut Option<Bounds>,
    cx: &mut Context,
) -> Result<&'a Bounds, ConversionError> {
    Ok(match pi {
        Some(value) => value,
        None => pi.insert(half_pi(cx)?),
    })
}

/// At a large magnitude, subtract atan(1/x) from π/2. A missing
/// magnitude denotes the limit at positive infinity.
fn positive(
    x: Option<Decimal>,
    pi: &mut Option<Bounds>,
    cx: &mut Context,
) -> Result<Bounds, ConversionError> {
    if let Some(t) = &x
        && *t <= Decimal::ONE
    {
        return unit(Bounds::singleton(t.clone())?.round_with(cx)?, cx);
    }
    let half = cached_half_pi(pi, cx)?;
    let Some(t) = x else {
        return Ok(half.clone());
    };
    let one = Bounds::singleton(Decimal::ONE)?;
    let r = one.div_with(&Bounds::singleton(t)?, cx)?;
    let correction = if r.hi.is_zero() || r.hi.adjusted() < -(cx.precision() as i64) {
        // The reciprocal can be subnormal. Keep the entire correction
        // using 0 <= atan(r) <= r rather than squaring a tiny endpoint.
        Bounds::new(Decimal::ZERO, r.hi)?
    } else {
        unit(r, cx)?
    };
    half.sub_with(&correction, cx)
}

/// Reflect both the argument and the direction on the negative side.
fn endpoint(
    x: Option<&Decimal>,
    mode: Rounding,
    pi: &mut Option<Bounds>,
    cx: &mut Context,
) -> Result<Decimal, ConversionError> {
    if let Some(t) = x
        && t.is_zero()
    {
        return directed(cx, mode, |c| c.round(t));
    }
    let mut work = work_context(cx, 16)?;
    let negative = x.map_or(mode == Floor, Decimal::is_sign_negative);
    let mode = match (negative, mode) {
        (true, Floor) => Ceiling,
        (true, Ceiling) => Floor,
        _ => mode,
    };
    let a = x.map(Decimal::abs);
    let y = if let Some(t) = &a
        && t.adjusted() < -(cx.precision() as i64) - 1
    {
        // Here t - t² <= atan(t) <= t. Keep the correction through
        // rounding even if the isolated product would underflow.
        directed(cx, mode, |c| {
            if mode == Floor {
                c.fma(&-t, t, t)
            } else {
                c.round(t)
            }
        })?
    } else {
        let result = positive(a, pi, &mut work);
        cx.raise(work.status());
        let bounds = result?;
        let y = if mode == Floor { bounds.lo } else { bounds.hi };
        directed(cx, mode, |c| c.round(&y))?
    };
    Ok(if negative { -y } else { y })
}

/// Arctangent is increasing, including its limiting values on rays.
fn image(
    lo: Option<&Decimal>,
    hi: Option<&Decimal>,
    cx: &mut Context,
) -> Result<Bounds, ConversionError> {
    let mut pi = None;
    let lower = endpoint(lo, Floor, &mut pi, cx)?;
    let upper = endpoint(hi, Ceiling, &mut pi, cx)?;
    Bounds::new(lower, upper)
}

impl Interval<Decimal> {
    /// Enclose principal arctangent in radians using outward arithmetic.
    /// Both signs of zero are preserved.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::singleton(Decimal::ONE)?;
    /// let y = x.atan_with(&mut Context::new(5)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::new(78539, 5), Decimal::new(78540, 5)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonzero arguments require a non-exact context with room for
    /// working guard digits within [`Context::MAX_PRECISION`] and
    /// available storage. Exceeding a limit gives
    /// [`ConversionError::Range`] and raises
    /// [`Status::INSUFFICIENT_STORAGE`]. Working and final conditions
    /// accumulate in the caller's context.
    pub fn atan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        image(Some(&self.lo), Some(&self.hi), cx)
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose principal arctangent, using the closed limits ±π/2 on
    /// unbounded sides and preserving the input decoration.
    ///
    /// # Errors
    ///
    /// The limits of [`Interval::atan_with`] also apply to ±π/2.
    pub fn atan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        Ok(Self::from(image(lo, hi, cx)?).weaken(self.decoration()))
    }
}

impl Ball<Decimal> {
    /// Enclose principal arctangent over the outward input interval.
    /// A point at zero retains the sign of its center.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::atan_with`] and ball conversion errors.
    pub fn atan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.atan_with(cx)?, cx)
    }
}
