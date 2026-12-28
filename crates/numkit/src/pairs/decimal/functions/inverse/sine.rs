//! Inverse circular and hyperbolic functions from distances to ±1.

use super::{Complex, Context, ConversionError, Decimal, Z, components, inverse_work};

/// Select the output angle and the signs before rounding.
#[derive(Clone, Copy)]
enum Function {
    /// Principal inverse sine.
    Asin,
    /// Principal inverse cosine.
    Acos,
    /// Principal inverse hyperbolic cosine.
    Acosh,
}

/// Return u = sqrt(alpha² − a²) and b = acosh(alpha), with a = |x|
/// and alpha the average of the distances to ±1. A point on the
/// segment [−1, 1] has already taken the scalar path.
fn distances(w: &mut Context, a: &Decimal, y: &Decimal) -> (Decimal, Decimal) {
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    if y.is_zero() {
        return (Decimal::ZERO, w.acosh(a));
    }
    let p = w.precision() as i64;
    if a.adjusted() > p + 3 || y.adjusted() > p + 3 {
        let log = super::super::log_abs(w, a, y);
        let ln2 = w.ln(&two);
        return (y.abs(), w.add(&log, &ln2));
    }
    let plus = w.add(a, &one);
    let gap = w.sub(a, &one).abs();
    let r = w.hypot(&plus, y);
    let s = w.hypot(&gap, y);
    let sum = w.add(&r, &s);
    let alpha = w.div(&sum, &two);

    // d² = alpha − max(a, 1). Rationalize the two differences
    // hypot(t,y) − t separately. Keep d itself to retain tiny y
    // without ever needing its square in the destination format.
    let mut term = |h: &Decimal, t: &Decimal| {
        let sum = w.add(h, t);
        let twice = w.add(&sum, &sum);
        let root = w.sqrt(&twice);
        w.div(y, &root)
    };
    let first = term(&r, &plus);
    let second = term(&s, &gap);
    let d = w.hypot(&first, &second);
    let root_gap = w.sqrt(&gap);
    let other = w.hypot(&root_gap, &d);
    let (minus_a, minus_one) = if a > &one { (d, other) } else { (other, d) };
    let sum_a = w.add(&alpha, a);
    let root_a = w.sqrt(&sum_a);
    let u = w.mul(&minus_a, &root_a);
    let sum_one = w.add(&alpha, &one);
    let root_one = w.sqrt(&sum_one);
    let sinh = w.mul(&minus_one, &root_one);
    (u, w.asinh(&sinh))
}

/// Evaluate the principal branches, preserving both zero signs.
fn inverse(x: &Decimal, y: &Decimal, f: Function, cx: &mut Context) -> Result<Z, ConversionError> {
    let a = x.abs();
    let negative = y.is_sign_negative();
    if y.is_zero() && a <= Decimal::ONE {
        // Clamped contexts can require a negative exponent even for zero.
        let zero = |w: &mut Context| w.round(&Decimal::ZERO);
        return match f {
            // Scalar asin preserves the input quantum at zero.
            Function::Asin if x.is_zero() => components(cx, |w| w.round(x), |w| w.round(y)),
            Function::Asin => components(cx, |w| w.asin(x), |w| w.round(y)),
            Function::Acos if x == &Decimal::ONE => components(cx, zero, |w| w.round(&-y)),
            Function::Acos => components(cx, |w| w.acos(x), |w| w.round(&-y)),
            Function::Acosh => {
                let angle = super::guarded(cx, |w| w.acos(x))?.with_sign(negative);
                components(cx, zero, |w| w.round(&angle))
            }
        };
    }
    if x.is_zero() {
        return match f {
            Function::Asin => components(cx, |w| w.round(x), |w| w.asinh(y)),
            Function::Acos => components(cx, |w| w.acos(x), |w| w.asinh(&-y)),
            Function::Acosh => {
                let angle = |w: &mut Context| w.atan2(y, &Decimal::ZERO);
                components(cx, |w| w.asinh(&y.abs()), angle)
            }
        };
    }

    let (re, im) = inverse_work(cx, &a, y, |w| {
        let (u, b) = distances(w, &a, y);
        match f {
            Function::Asin => (w.atan2(x, &u), b.with_sign(negative)),
            Function::Acos => (w.atan2(&u, x), b.with_sign(!negative)),
            Function::Acosh => (b, w.atan2(&u.with_sign(negative), x)),
        }
    })?;
    components(cx, |w| w.round(&re), |w| w.round(&im))
}

impl Complex<Decimal> {
    /// Principal inverse sine in radians. The imaginary sign selects
    /// the side of the real cuts outside [−1, 1]. Composite formulas
    /// use 24 to 536 guard digits where available. Their results can
    /// differ from rounding the exact value once.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components and exhausted work limits.
    pub fn asin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        inverse(&self.re, &self.im, Function::Asin, cx)
    }

    /// Principal inverse cosine in radians with real part in [0, π].
    /// Uses the cuts and working precision of [`Self::asin_with`].
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components and exhausted work limits.
    pub fn acos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        inverse(&self.re, &self.im, Function::Acos, cx)
    }

    /// Principal inverse hyperbolic sine. The real sign selects the side
    /// of the cuts beyond ±i. Uses the working precision of [`Self::asin_with`].
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components and exhausted work limits.
    pub fn asinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        let z = inverse(&self.im, &self.re, Function::Asin, cx)?;
        Ok(Self::new(z.im, z.re))
    }

    /// Principal inverse hyperbolic cosine with nonnegative real part.
    /// The imaginary sign selects the side of the cut for real inputs
    /// below one. Uses the working precision of [`Self::asin_with`].
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components and exhausted work limits.
    pub fn acosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        inverse(&self.re, &self.im, Function::Acosh, cx)
    }
}
