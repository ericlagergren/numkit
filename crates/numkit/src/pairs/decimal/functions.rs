//! Elementary functions of a finite complex decimal.

mod trig;

use super::{components, directed};
use crate::{Complex, Context, ConversionError, Decimal, MAX_PRECISION, Rounding, Status};

/// Use the full decimal exponent range for intermediates. Keep an exact
/// caller exact. Never use an overflow or underflow of the workspace as
/// an estimate of a component.
fn guarded<T>(cx: &mut Context, f: impl FnOnce(&mut Context) -> T) -> Result<T, ConversionError> {
    guarded_extra(cx, 0, f)
}

/// Allow additional working places for a known small correction.
fn guarded_extra<T>(
    cx: &mut Context,
    extra: usize,
    f: impl FnOnce(&mut Context) -> T,
) -> Result<T, ConversionError> {
    let mut work = Context {
        p: (cx.precision() + 24 + extra).min(MAX_PRECISION),
        exact: cx.exact,
        ..Context::DEFAULT
    };
    let value = f(&mut work);
    let flags = work.status();
    cx.raise(flags);
    if flags.intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::UNDERFLOW) {
        return Err(ConversionError::Range);
    }
    if flags.intersects(Status::INVALID_OPERATION | Status::DIVISION_BY_ZERO) {
        return Err(ConversionError::Invalid);
    }
    Ok(value)
}

mod inverse;

/// Reflect the directional modes when a root will be negated.
fn signed_root(cx: &mut Context, x: &Decimal, negative: bool) -> Decimal {
    if !negative {
        return cx.sqrt_round(x, cx.rounding);
    }
    let mode = match cx.rounding {
        Rounding::Floor => Rounding::Ceiling,
        Rounding::Ceiling => Rounding::Floor,
        Rounding::HalfFloor => Rounding::HalfCeiling,
        Rounding::HalfCeiling => Rounding::HalfFloor,
        other => other,
    };
    -cx.sqrt_round(x, mode)
}

/// Natural log of the modulus for two nonzero coordinates.
fn log_abs(work: &mut Context, x: &Decimal, y: &Decimal) -> Decimal {
    let (a, b) = if x.cmp_mag(y).is_gt() { (y, x) } else { (x, y) };
    let b = b.abs();
    let two = Decimal::from(2);
    if b >= Decimal::new(5, 1) && b <= Decimal::new(15, 1) {
        // Form b² + a² - 1 with one rounding *after* cancellation.
        // The two factors use at most one extra digit beside b.
        let mut exact = Context::UNLIMITED;
        let minus = exact.sub(&b, &Decimal::ONE);
        let plus = exact.add(&b, &Decimal::ONE);
        if !minus.is_finite() || !plus.is_finite() {
            return work.limit();
        }
        let delta = work.mul_add_mul(&minus, &plus, a, a);
        let log = work.ln_1p(&delta);
        return work.div(&log, &two);
    }
    // Neither the squares nor even the modulus need fit. Outside the
    // near-unit region a sufficiently small correction is negligible
    // relative to log(b). Avoid underflow when exponents are far apart.
    let main = work.ln(&b);
    if b.adjusted() - a.adjusted() > work.precision() as i64 + 2 {
        return main;
    }
    let ratio = work.div(a, &b);
    let square = work.mul(&ratio, &ratio);
    let log = work.ln_1p(&square);
    let correction = work.div(&log, &two);
    work.add(&main, &correction)
}

/// Larger component of the principal square root in absolute value,
/// for nonzero x and y. Remove an even power of ten exactly before forming
/// the norm and the sum. The smaller scaled coordinate can be outside
/// the public exponent range and stays internal to the arithmetic.
fn dominant_root(work: &mut Context, x: &Decimal, y: &Decimal) -> Decimal {
    let mut a = x.abs();
    let mut b = y.abs();
    let e = a.adjusted().max(b.adjusted()).div_euclid(2);
    a.exp -= 2 * e;
    b.exp -= 2 * e;
    let norm = work.hypot(&a, &b);
    let sum = work.add(&norm, &a);
    let half = work.div(&sum, &Decimal::from(2));
    let mut root = work.sqrt(&half);
    if root.is_finite() {
        root.exp += e;
    }
    root
}

mod principal;

/// Elementary functions of finite complex decimals. The argument and
/// imaginary part of the logarithm are in radians. The input imaginary
/// sign selects the side of the negative real axis, including at zero.
///
/// Argument, exponential, logarithm and root formulas use nearest-even
/// intermediates with up to 24 extra significant digits. Each final component uses the caller's rounding
/// mode and exponent range. The staged results can differ from rounding
/// an exact value once. Working and final conditions accumulate in the
/// caller without changing its settings.
///
/// ```
/// use numkit::{Complex, Context, Decimal};
/// let mut cx = Context::new(20)?;
/// let z = Complex::new(Decimal::from(-4), -Decimal::ZERO);
/// assert_eq!(z.sqrt_with(&mut cx)?.im, Decimal::from(-2));
/// assert_eq!(z.ln_with(&mut cx)?.im, -cx.pi());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
impl Complex<Decimal> {
    /// Principal argument using [`Context::atan2`]. At the origin, real
    /// +0 gives signed zero and real −0 gives signed π.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components and exhausted scalar work limits.
    pub fn arg_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        self.require_finite()?;
        directed(cx, cx.rounding, |c| c.atan2(&self.im, &self.re))
    }

    /// Exponential via exp(x) times the cosine and sine of y. On the
    /// real axis use [`Context::exp_certified`] and preserve a signed
    /// imaginary zero.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components, overflow, intermediate underflow
    /// outside the full decimal range and exhausted scalar work limits.
    pub fn exp_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        if self.im.is_zero() {
            return components(cx, |c| c.exp_certified(&self.re), |c| c.round(&self.im));
        }
        if self.re.is_zero() {
            return components(cx, |c| c.cos(&self.im), |c| c.sin(&self.im));
        }
        let (radius, (sin, cos)) = guarded(cx, |w| (w.exp(&self.re), w.sin_cos(&self.im)))?;
        components(cx, |c| c.mul(&radius, &cos), |c| c.mul(&radius, &sin))
    }

    /// Principal natural logarithm. Near the unit circle, evaluate
    /// log1p of the squared modulus minus one to retain a small real
    /// part. The imaginary part equals [`Self::arg_with`].
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and the origin ([`ConversionError::DivisionByZero`])
    /// before updating the context. Scalar work or range limits return
    /// [`ConversionError::Range`].
    pub fn ln_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        if self.im.is_zero() && self.re.is_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        let im = self.arg_with(cx);
        let re = if self.im.is_zero() || self.re.is_zero() {
            let x = if self.im.is_zero() {
                &self.re
            } else {
                &self.im
            };
            directed(cx, cx.rounding, |c| c.ln_certified(&x.abs()))
        } else {
            let value = guarded(cx, |w| log_abs(w, &self.re, &self.im))?;
            directed(cx, cx.rounding, |c| c.round(&value))
        };
        Ok(Self::new(re?, im?))
    }

    /// Principal square root with nonnegative real part. Compute the
    /// larger magnitude first and recover the smaller one by division.
    /// The input imaginary sign is preserved, including signed zero.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components, overflow and work limits. An
    /// irrational root in [`Context::UNLIMITED`] is invalid.
    pub fn sqrt_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        if self.im.is_zero() {
            let mag = self.re.abs();
            if self.re.is_sign_negative() && !self.re.is_zero() {
                let im = directed(cx, cx.rounding, |c| {
                    signed_root(c, &mag, self.im.is_sign_negative())
                })?;
                return Ok(Self::new(Decimal::ZERO, im));
            }
            return components(
                cx,
                |c| c.sqrt_round(&mag, c.rounding),
                |c| c.round(&self.im),
            );
        }
        if self.re.is_zero() {
            let half = cx.product(&self.im.abs(), &Decimal::new(5, 1));
            return components(
                cx,
                |c| c.sqrt_round(&half, c.rounding),
                |c| signed_root(c, &half, self.im.is_sign_negative()),
            );
        }
        let t = guarded(cx, |w| dominant_root(w, &self.re, &self.im))?;
        let twice = cx.product(&t, &Decimal::from(2));
        if self.re.is_sign_negative() {
            let im = t.with_sign(self.im.is_sign_negative());
            components(cx, |c| c.div(&self.im.abs(), &twice), |c| c.round(&im))
        } else {
            components(cx, |c| c.round(&t), |c| c.div(&self.im, &twice))
        }
    }
}

impl Complex<Decimal> {
    /// Return the magnitude and principal argument in radians. The
    /// argument uses [`Self::arg_with`], including at signed zeros.
    /// Both calculations contribute to the caller's flags.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components, overflow and exhausted work limits.
    /// An irrational magnitude in [`Context::UNLIMITED`] is invalid.
    pub fn to_polar_with(&self, cx: &mut Context) -> Result<(Decimal, Decimal), ConversionError> {
        self.require_finite()?;
        let radius = self.abs_with(cx);
        let angle = self.arg_with(cx);
        Ok((radius?, angle?))
    }

    /// Convert a nonnegative radius and an angle in radians to Cartesian
    /// coordinates. A negative zero radius is treated as positive zero.
    /// The signs of cosine and sine select the signs of zero components.
    /// At angle ±0 the imaginary component has the angle's sign.
    ///
    /// The unit vector uses nearest-even rounding with 24 guard digits
    /// plus twice the number of fractional places, up to 512 additional
    /// digits and subject to [`MAX_PRECISION`]. The final products use
    /// the caller's mode and exponent range. Rounding occurs in stages.
    ///
    /// ```
    /// use numkit::{Complex, Context, Decimal};
    /// let mut cx = Context::new(16)?;
    /// let r = Decimal::from(5);
    /// let z = Complex::from_polar_with(&r, &-Decimal::ZERO, &mut cx)?;
    /// let (radius, angle) = z.to_polar_with(&mut cx)?;
    /// assert_eq!(radius, r);
    /// assert!(angle.is_zero() && angle.is_sign_negative());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonfinite inputs and negative nonzero radii (`Invalid`) fail
    /// before updating flags. Overflow, working underflow and exhausted
    /// trigonometric work limits return `Range`, even for zero radius.
    pub fn from_polar_with(
        radius: &Decimal,
        angle: &Decimal,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        if !radius.is_finite() || !angle.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if radius.is_sign_negative() && !radius.is_zero() {
            return Err(ConversionError::Invalid);
        }
        if angle.is_zero() {
            let x = radius.abs();
            return components(cx, |c| c.round(&x), |c| c.round(angle));
        }
        let (sin, cos) = guarded(cx, |w| {
            // Near zero the relative corrections to 1 and θ are O(θ²).
            let places = (-angle.exp).clamp(0, 256) as usize;
            w.p = (w.p + 2 * places).min(MAX_PRECISION);
            w.sin_cos(angle)
        })?;
        if radius.is_zero() {
            // Keep the radius quantum, independent of guard precision.
            let x = radius.copy_sign(&cos);
            let y = radius.copy_sign(&sin);
            return components(cx, |c| c.round(&x), |c| c.round(&y));
        }
        components(cx, |c| c.mul(radius, &cos), |c| c.mul(radius, &sin))
    }
}
