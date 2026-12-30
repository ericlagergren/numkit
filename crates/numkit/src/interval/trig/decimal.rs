//! Paired circular enclosures by halving, alternating series and short arcs.

use crate::{
    Ball, Context, ConversionError, Decimal, ExtendedInterval, Interval,
    Rounding::{Ceiling, Floor},
    Status,
    interval::directed,
};

mod tangent;

/// Guard digits cover the amplification from repeated angle doubling.
const GUARD: usize = 64;

/// A convenient step strictly below π.
const STEP: Decimal = Decimal::new(314, 2);

/// Outward values at the working precision.
type Bounds = Interval<Decimal>;

/// Sine first, cosine second.
type Pair = (Bounds, Bounds);

/// Report a reduction or precision limit without changing caller settings.
const fn limit(cx: &mut Context) -> ConversionError {
    cx.raise(Status::INSUFFICIENT_STORAGE);
    ConversionError::Range
}

/// Build a non-exact working context with `extra` guard digits, or
/// signal [`Status::INSUFFICIENT_STORAGE`] if limits are exceeded.
pub(super) fn work_context(cx: &mut Context, extra: usize) -> Result<Context, ConversionError> {
    let Some(p) = cx
        .precision()
        .checked_add(extra)
        .filter(|&p| p <= Context::MAX_PRECISION && crate::coeff::fits(p as u64))
    else {
        return Err(limit(cx));
    };
    if cx.exact {
        return Err(limit(cx));
    }
    Ok(Context {
        p,
        ..Context::DEFAULT
    })
}

/// The full codomain of either component.
fn unit() -> Result<Bounds, ConversionError> {
    Bounds::new(-Decimal::ONE, Decimal::ONE)
}

/// Bound the next positive term using only the two matching corners.
fn step(t: &Bounds, z: &Bounds, n: usize, cx: &mut Context) -> Result<Bounds, ConversionError> {
    let d = Decimal::from(n);
    Bounds::new(
        directed(cx, Floor, |c| {
            let v = c.mul(&t.lo, &z.lo);
            c.div(&v, &d)
        })?,
        directed(cx, Ceiling, |c| {
            let v = c.mul(&t.hi, &z.hi);
            c.div(&v, &d)
        })?,
    )
}

/// At 0 <= z <= 1/2 each alternating tail lies between zero and
/// the next term, including its sign. Keep the linear term explicitly.
fn series(z: Bounds, cx: &mut Context) -> Result<Pair, ConversionError> {
    let mut sine = z.clone();
    let mut cosine = Bounds::singleton(Decimal::ONE)?;
    let mut term = z.clone();
    let mut n = 1;
    loop {
        let mut even = step(&term, &z, 2 * n, cx)?;
        let mut odd = step(&even, &z, 2 * n + 1, cx)?;
        let stop = n == cx.precision()
            || even.hi.is_zero()
            || even.hi.adjusted() < -(cx.precision() as i64);
        if stop {
            even.lo = Decimal::ZERO;
            odd.lo = Decimal::ZERO;
        }
        if n % 2 == 1 {
            cosine = cosine.sub_with(&even, cx)?;
            sine = sine.sub_with(&odd, cx)?;
        } else {
            cosine = cosine.add_with(&even, cx)?;
            sine = sine.add_with(&odd, cx)?;
        }
        if stop {
            return Ok((clip(sine)?, clip(cosine)?));
        }
        term = odd;
        n += 1;
    }
}

/// For tiny positive t, sin(t) lies in [t − t², t] and cos(t) in
/// [1 − t², 1]. Fuse the correction to avoid losing it to underflow.
fn tiny(t: &Decimal, cx: &mut Context) -> Result<Pair, ConversionError> {
    let s = directed(cx, Floor, |c| c.fma(&-t, t, t))?;
    let c = directed(cx, Floor, |c| c.fma(&-t, t, &Decimal::ONE))?;
    let hi = directed(cx, Ceiling, |c| c.round(t))?;
    Ok((Bounds::new(s, hi)?, Bounds::new(c, Decimal::ONE)?))
}

/// Restore the known codomain after doubling.
fn clip(x: Bounds) -> Result<Bounds, ConversionError> {
    x.intersection(unit()?).ok_or(ConversionError::Invalid)
}

/// Enclose sine and cosine of a large positive argument via certified
/// phase reduction when the magnitude exceeds 2^63.
fn certified_positive(t: &Decimal, cx: &mut Context) -> Result<Pair, ConversionError> {
    let mut lo_cx = cx.with_rounding(Floor);
    lo_cx.clear_status();
    let (s_lo, c_lo) = lo_cx.sin_cos_certified(t);
    let lo_flags = lo_cx.status();
    if lo_flags.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
        || !s_lo.is_finite()
        || !c_lo.is_finite()
    {
        cx.raise(lo_flags);
        return Err(limit(cx));
    }
    let mut hi_cx = cx.with_rounding(Ceiling);
    hi_cx.clear_status();
    let (s_hi, c_hi) = hi_cx.sin_cos_certified(t);
    let flags = lo_flags | hi_cx.status();
    cx.raise(flags);
    if flags.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
        || !s_hi.is_finite()
        || !c_hi.is_finite()
    {
        return Err(limit(cx));
    }
    Ok((
        clip(Bounds::new(s_lo, s_hi)?)?,
        clip(Bounds::new(c_lo, c_hi)?)?,
    ))
}

/// Compute a representable split point `lo + delta` rounded toward
/// negative infinity with enough digits not to collapse to `lo`.
pub(super) fn split_point(
    lo: &Decimal,
    delta: &Decimal,
    cx: &mut Context,
) -> Result<Option<Decimal>, ConversionError> {
    if lo.adjusted() < 0 {
        return directed(cx, Floor, |c| c.add(lo, delta)).map(Some);
    }
    let Some(need) = usize::try_from(lo.adjusted())
        .ok()
        .and_then(|e| e.checked_add(16))
    else {
        return Ok(None);
    };
    if need <= cx.precision() {
        return directed(cx, Floor, |c| c.add(lo, delta)).map(Some);
    }
    if need > Context::MAX_PRECISION || !crate::coeff::fits(need as u64) {
        return Ok(None);
    }
    let mut wide = Context {
        p: need,
        ..Context::DEFAULT
    };
    let mid = directed(&mut wide, Floor, |c| c.add(lo, delta));
    cx.raise(wide.status() & !(Status::INEXACT | Status::ROUNDED));
    mid.map(Some)
}

/// Reduce a nonnegative input up to 2^63 by an exact power of two up
/// to 2^64, or fall back to certified phase reduction for larger
/// magnitudes. Check the rounded endpoint before relying on the
/// alternating series bound.
fn positive(t: &Decimal, cx: &mut Context) -> Result<Pair, ConversionError> {
    if t.adjusted() < -(cx.precision() as i64) {
        return tiny(t, cx);
    }
    let half = Decimal::new(5, 1);
    let mut threshold = half.clone();
    let mut halves = 0;
    while *t > threshold {
        if halves == 64 {
            return certified_positive(t, cx);
        }
        threshold = Decimal::new(1i128 << halves, 0);
        halves += 1;
    }
    let divisor = Decimal::new(1i128 << halves, 0);
    let lo = directed(cx, Floor, |c| c.div(t, &divisor))?;
    let hi = directed(cx, Ceiling, |c| c.div(t, &divisor))?;
    if lo < Decimal::ZERO || hi > half {
        return Err(limit(cx));
    }
    let (mut sine, mut cosine) = series(Bounds::new(lo, hi)?, cx)?;
    let one = Bounds::singleton(Decimal::ONE)?;
    for _ in 0..halves {
        let product = sine.mul_with(&cosine, cx)?;
        let square = cosine.square_with(cx)?;
        sine = clip(product.add_with(&product, cx)?)?;
        cosine = clip(square.add_with(&square, cx)?.sub_with(&one, cx)?)?;
    }
    Ok((sine, cosine))
}

/// Reflect the odd component and preserve an exact signed zero.
fn sample(x: &Decimal, cx: &mut Context) -> Result<Pair, ConversionError> {
    if x.is_zero() {
        let zero = Bounds::singleton(x.clone())?;
        return Ok((zero, Bounds::singleton(Decimal::ONE)?));
    }
    let (s, c) = positive(&x.abs(), cx)?;
    if x.is_sign_negative() {
        Ok((s.try_neg()?, c))
    } else {
        Ok((s, c))
    }
}

/// On an arc shorter than π, a maximum needs positive then negative
/// slope and at least one positive endpoint value. Reverse for a minimum.
fn extrema(a: &Bounds, b: &Bounds, da: &Bounds, db: &Bounds) -> Bounds {
    let mut range = a.clone().hull(b.clone());
    if da.hi > Decimal::ZERO && db.lo < Decimal::ZERO && range.hi > Decimal::ZERO {
        range.hi = Decimal::ONE;
    }
    if da.lo < Decimal::ZERO && db.hi > Decimal::ZERO && range.lo < Decimal::ZERO {
        range.lo = -Decimal::ONE;
    }
    range
}

/// The derivative of sine is cosine and that of cosine is negative sine.
fn arc(a: &Pair, b: &Pair) -> Result<Pair, ConversionError> {
    let sine = extrema(&a.0, &b.0, &a.1, &b.1);
    let left = a.0.clone().try_neg()?;
    let right = b.0.clone().try_neg()?;
    let cosine = extrema(&a.1, &b.1, &left, &right);
    Ok((sine, cosine))
}

/// A safe fallback for long or unresolved arcs.
fn whole() -> Result<Pair, ConversionError> {
    Ok((unit()?, unit()?))
}

/// Split at most once. The width probe is separate so a width overflow
/// can select the full codomain without reporting an overflow of the result.
fn image(x: &Bounds, cx: &mut Context) -> Result<Pair, ConversionError> {
    if x.is_singleton() {
        return sample(&x.lo, cx);
    }
    let mut probe = cx.with_rounding(Ceiling);
    let width = probe.sub(&x.hi, &x.lo);
    if probe.status().contains(Status::OVERFLOW) || width > Decimal::new(628, 2) {
        return whole();
    }
    cx.raise(probe.status());
    if !width.is_finite() {
        return Err(ConversionError::Range);
    }
    if width <= STEP {
        let a = sample(&x.lo, cx)?;
        let b = sample(&x.hi, cx)?;
        return arc(&a, &b);
    }
    let Some(mid) = split_point(&x.lo, &STEP, cx)? else {
        return whole();
    };
    if mid <= x.lo || mid >= x.hi {
        return whole();
    }
    let left = directed(cx, Ceiling, |c| c.sub(&mid, &x.lo))?;
    let right = directed(cx, Ceiling, |c| c.sub(&x.hi, &mid))?;
    let bound = Decimal::new(3141, 3);
    if left > bound || right > bound {
        return whole();
    }
    let a = sample(&x.lo, cx)?;
    let b = sample(&x.hi, cx)?;
    let m = sample(&mid, cx)?;
    let (s, c) = arc(&a, &m)?;
    let (t, d) = arc(&m, &b)?;
    Ok((s.hull(t), c.hull(d)))
}

impl Interval<Decimal> {
    /// Enclose sine and cosine in radians, sharing argument reduction
    /// and the series at each endpoint. The pair is in that order.
    /// Arcs wider than 6.28 radians may return both full codomains.
    /// Working and final flags accumulate in the caller's context.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(Decimal::ZERO, Decimal::from(2))?;
    /// let (s, c) = x.sin_cos_with(&mut Context::new(5)?)?;
    /// assert_eq!(s.into_bounds(), (Decimal::ZERO, Decimal::ONE));
    /// assert_eq!(c.into_bounds(), (Decimal::new(-41615, 5), Decimal::ONE));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonzero arguments require a non-exact context with room for
    /// working guard digits within [`Context::MAX_PRECISION`] and
    /// available storage. Narrow intervals whose endpoints exceed storage
    /// limits for phase reduction, or exact contexts on nonzero inputs,
    /// return [`ConversionError::Range`] and raise
    /// [`Status::INSUFFICIENT_STORAGE`].
    pub fn sin_cos_with(&self, cx: &mut Context) -> Result<(Self, Self), ConversionError> {
        if self.lo.is_zero() && self.hi.is_zero() {
            let sine = self.round_with(cx)?;
            return Ok((sine, Self::singleton(cx.round(&Decimal::ONE))?));
        }
        let mut work = work_context(cx, GUARD)?;
        let result = image(self, &mut work);
        cx.raise(work.status());
        let (s, c) = result?;
        Ok((s.round_with(cx)?, c.round_with(cx)?))
    }

    /// Enclose sine in radians, including interior extrema.
    ///
    /// # Errors
    ///
    /// Uses the same evaluation and limits as [`Self::sin_cos_with`].
    pub fn sin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.sin_cos_with(cx)?.0)
    }

    /// Enclose cosine in radians, including interior extrema.
    ///
    /// # Errors
    ///
    /// Uses the same evaluation and limits as [`Self::sin_cos_with`].
    pub fn cos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.sin_cos_with(cx)?.1)
    }
}

impl Ball<Decimal> {
    /// Enclose sine and cosine in radians over the outward input
    /// interval. A point at signed zero retains its sign in sine.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::sin_cos_with`] and ball conversion errors.
    pub fn sin_cos_with(&self, cx: &mut Context) -> Result<(Self, Self), ConversionError> {
        if self.is_singleton() && self.center().is_zero() {
            let zero = cx.round(&Decimal::ZERO);
            let sine = Self::new(cx.round(self.center()), zero.clone())?;
            let cosine = Self::new(cx.round(&Decimal::ONE), zero)?;
            return Ok((sine, cosine));
        }
        let (s, c) = self.interval_with(cx)?.sin_cos_with(cx)?;
        let sine = Self::from_interval_with(s, cx)?;
        let cosine = Self::from_interval_with(c, cx)?;
        Ok((sine, cosine))
    }

    /// Enclose sine over the outward input interval in radians.
    ///
    /// # Errors
    ///
    /// Uses the same evaluation and limits as [`Self::sin_cos_with`].
    pub fn sin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.sin_cos_with(cx)?.0)
    }

    /// Enclose cosine over the outward input interval in radians.
    ///
    /// # Errors
    ///
    /// Uses the same evaluation and limits as [`Self::sin_cos_with`].
    pub fn cos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.sin_cos_with(cx)?.1)
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose sine and cosine in radians. Each unbounded input
    /// gives both full unit ranges with the original decoration.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::sin_cos_with`] errors on bounded inputs.
    pub fn sin_cos_with(&self, cx: &mut Context) -> Result<(Self, Self), ConversionError> {
        let (sine, cosine) = match self.as_bounds() {
            None => return Ok((self.clone(), self.clone())),
            Some((Some(lo), Some(hi))) => {
                let x = Bounds::new(lo.clone(), hi.clone())?;
                x.sin_cos_with(cx)?
            }
            Some(_) => {
                let full = unit()?.round_with(cx)?;
                (full.clone(), full)
            }
        };
        let d = self.decoration();
        Ok((Self::from(sine).weaken(d), Self::from(cosine).weaken(d)))
    }

    /// Enclose sine in radians, preserving the input decoration.
    ///
    /// # Errors
    ///
    /// Uses the same evaluation and limits as [`Self::sin_cos_with`].
    pub fn sin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.sin_cos_with(cx)?.0)
    }

    /// Enclose cosine in radians, preserving the input decoration.
    ///
    /// # Errors
    ///
    /// Uses the same evaluation and limits as [`Self::sin_cos_with`].
    pub fn cos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.sin_cos_with(cx)?.1)
    }
}
