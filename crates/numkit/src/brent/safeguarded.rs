//! Open root-finding steps inside a sign bracket.

use core::mem;

use super::{
    BrentRoot, BrentStop, Context, ConversionError, Decimal, Rounding, Sample, finish, ordered,
    secant,
};

/// Derivative data supplied alongside a function value.
enum Slope {
    /// Estimate the slope from the two most recent samples.
    Secant,
    /// The first derivative.
    Newton(Decimal),
    /// First and second derivatives, in that order.
    Halley(Decimal, Decimal),
}

impl Slope {
    /// Reject nonfinite callback data even if a fallback could ignore it.
    const fn finite(&self) -> bool {
        match self {
            Self::Secant => true,
            Self::Newton(d) => d.is_finite(),
            Self::Halley(d, dd) => d.is_finite() && dd.is_finite(),
        }
    }

    /// Return an interpolated abscissa or ask the caller to bisect.
    fn trial(&self, mut cx: Context, previous: &Sample, current: &Sample) -> Option<Decimal> {
        let x = &current.x;
        let y = &current.y;
        let trial = match self {
            Self::Secant => {
                let offset = secant(&mut cx, previous, current)?;
                cx.add(x, &offset)
            }
            Self::Newton(d) | Self::Halley(d, _) => {
                if d.is_zero() {
                    return None;
                }
                // Halley's denominator is f' - f f'' / (2 f').
                // Avoid separately squaring a potentially very large f'.
                let adjusted;
                let denominator = if let Self::Halley(_, dd) = self {
                    let curvature = cx.mul_div(y, dd, d);
                    if !curvature.is_finite() {
                        return None;
                    }
                    adjusted = cx.fma(&Decimal::new(-5, 1), &curvature, d);
                    if adjusted.is_zero() || !adjusted.is_finite() {
                        return None;
                    }
                    &adjusted
                } else {
                    d
                };
                let correction = cx.div(y, denominator);
                cx.sub(x, &correction)
            }
        };
        trial.is_finite().then_some(trial)
    }
}

/// Start at the endpoint with smaller residual. Keep the most recent
/// sample separate from the opposite endpoint so that a secant always
/// uses consecutive evaluations, even when they have the same sign.
fn solve(
    lower: Decimal,
    upper: Decimal,
    precision: usize,
    tolerance: &Decimal,
    limit: u32,
    mut f: impl FnMut(&mut Context, &Decimal) -> Result<(Decimal, Slope), ConversionError>,
) -> Result<BrentRoot, ConversionError> {
    let base = Context::new(precision).map_err(|_| ConversionError::Range)?;
    if !lower.is_finite() || !upper.is_finite() || !tolerance.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if lower > upper || *tolerance < Decimal::ZERO {
        return Err(ConversionError::Invalid);
    }
    let mut evaluate = |x: Decimal| {
        let mut cx = base;
        let (y, slope) = f(&mut cx, &x)?;
        if !y.is_finite() || !slope.finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok((Sample { x, y }, slope))
    };
    let (mut a, mut da) = evaluate(lower)?;
    if a.y.is_zero() {
        return finish(&a, &a, 0, BrentStop::Zero);
    }
    if a.x == upper {
        return Err(ConversionError::Invalid);
    }
    let (mut b, mut db) = evaluate(upper)?;
    if b.y.is_zero() {
        return finish(&b, &b, 0, BrentStop::Zero);
    }
    if a.y.is_sign_negative() == b.y.is_sign_negative() {
        return Err(ConversionError::Invalid);
    }
    if a.y.total_cmp_abs(&b.y).is_lt() {
        mem::swap(&mut a, &mut b);
        mem::swap(&mut da, &mut db);
    }

    let mut previous = a.clone();
    let mut cx = base;
    let half = Decimal::new(5, 1);
    let mut iterations = 0;
    let mut slow = 0;
    let stop = loop {
        let (lo, hi) = ordered(&a.x, &b.x);
        let width = base.with_rounding(Rounding::Ceiling).sub(hi, lo);
        if width.is_nan() {
            return Err(ConversionError::Range);
        }
        if width <= *tolerance {
            break BrentStop::Tolerance;
        }
        if iterations == limit {
            break BrentStop::Limit;
        }
        // Force a midpoint after two consecutive interpolations that
        // each failed to halve the residual. Reject rounded endpoints.
        let trial = if slow < 2 {
            db.trial(base, &previous, &b).filter(|x| lo < x && x < hi)
        } else {
            None
        };
        let bisect = trial.is_none();
        let x = trial.unwrap_or_else(|| cx.mul_add_mul(lo, &half, hi, &half));
        if !x.is_finite() {
            return Err(ConversionError::Range);
        }
        if x <= *lo || x >= *hi {
            break BrentStop::Resolution;
        }
        let (next, slope) = evaluate(x)?;
        iterations += 1;
        if next.y.is_zero() {
            return finish(&next, &next, iterations, BrentStop::Zero);
        }
        slow = if bisect || next.y.abs() <= cx.mul(&half, &b.y.abs()) {
            0
        } else {
            slow + 1
        };
        previous = b;
        if a.y.is_sign_negative() == next.y.is_sign_negative() {
            a = previous.clone();
        }
        b = next;
        db = slope;
    };
    if a.y.total_cmp_abs(&b.y).is_lt() {
        mem::swap(&mut a, &mut b);
    }
    finish(&a, &b, iterations, stop)
}

impl Decimal {
    /// Find a zero by safeguarded secant steps and bisection.
    ///
    /// Give ordered finite endpoints with opposite callback signs or an
    /// endpoint zero. Start at the endpoint with smaller absolute residual.
    /// Each secant then uses the last two trials, even on the same side of
    /// the root. A repeated ordinate, an unusable step or two consecutive
    /// interpolations that fail to halve the residual trigger bisection.
    ///
    /// As for [Brent's method](Self::brent), each callback gets a fresh
    /// nearest-even context. The bracket assumes continuity and reliable
    /// signs. A computed zero can reflect rounding. The absolute width
    /// test uses upward rounding and a zero tolerance disables it. The
    /// budget excludes the initial endpoint evaluations.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for reversed or unbracketed
    /// endpoints or negative tolerance, [`ConversionError::NonFinite`] for
    /// nonfinite inputs or outputs and [`ConversionError::Range`] for
    /// invalid precision or arithmetic limits. Propagates callback errors.
    pub fn secant(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<BrentRoot, ConversionError> {
        solve(lower, upper, precision, tolerance, limit, |cx, x| {
            Ok((f(cx, x)?, Slope::Secant))
        })
    }

    /// Find a zero by safeguarded Newton steps. Return `(f, f')` from
    /// each callback. A zero derivative triggers bisection. See
    /// [`Self::secant`] for the bracket, budget and progress tests.
    ///
    /// # Errors
    ///
    /// As for [`Self::secant`]. Both callback outputs must be finite.
    pub fn newton(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<(Self, Self), ConversionError>,
    ) -> Result<BrentRoot, ConversionError> {
        solve(lower, upper, precision, tolerance, limit, |cx, x| {
            let (y, d) = f(cx, x)?;
            Ok((y, Slope::Newton(d)))
        })
    }

    /// Find a zero by safeguarded Halley steps. Return `(f, f', f'')`
    /// from each callback. A zero derivative or zero Halley denominator
    /// triggers bisection. See [`Self::secant`] for the bracket, budget
    /// and progress tests.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// let r = D::halley(D::ONE, D::from(2), 40, &D::new(1, 25), 100, |cx, x| {
    ///     Ok((cx.fma(x, x, &D::from(-2)), cx.add(x, x), D::from(2)))
    /// })?;
    /// assert!(r.residual.abs() < D::new(1, 24));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::secant`]. All three callback outputs must be finite.
    pub fn halley(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<(Self, Self, Self), ConversionError>,
    ) -> Result<BrentRoot, ConversionError> {
        solve(lower, upper, precision, tolerance, limit, |cx, x| {
            let (y, d, dd) = f(cx, x)?;
            Ok((y, Slope::Halley(d, dd)))
        })
    }
}
