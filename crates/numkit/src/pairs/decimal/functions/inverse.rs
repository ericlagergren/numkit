//! Principal inverse functions with explicit precision and signed cuts.

mod sine;

use super::{Complex, Context, ConversionError, Decimal, components, guarded};

/// A complex decimal with finite components.
type Z = Complex<Decimal>;

/// At very large radii only the leading real term x / |z|² affects
/// the working precision. Divide by the larger factor last.
fn distant(w: &mut Context, a: &Decimal, y: &Decimal) -> (Decimal, Decimal) {
    let (hi, lo) = if a.cmp_mag(y).is_lt() {
        (y.abs(), a)
    } else {
        (a.clone(), y)
    };
    let mut re = w.div(a, &hi);
    if !lo.is_zero() && hi.adjusted() - lo.adjusted() <= w.precision() as i64 + 2 {
        let ratio = w.div(lo, &hi);
        let norm = w.fma(&ratio, &ratio, &Decimal::ONE);
        re = w.div(&re, &norm);
    }
    let zero = Decimal::ZERO.with_sign(y.is_sign_negative());
    let angle = w.atan2(&zero, &-Decimal::ONE);
    (w.div(&re, &hi), w.div(&angle, &Decimal::from(2)))
}

/// Compute atanh(x + i y) for nonzero x, outside the scalar case.
fn cartesian(w: &mut Context, a: &Decimal, y: &Decimal) -> (Decimal, Decimal) {
    let p = w.precision() as i64;
    if a.adjusted() > p + 3 || (!y.is_zero() && y.adjusted() > p + 3) {
        return distant(w, a, y);
    }
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    let four = Decimal::from(4);
    let left = w.sub(&one, a);
    let right = w.add(&one, a);
    let near = w.hypot(&left, y);
    let re = if near < Decimal::new(5, 1) {
        // Close to a pole the logarithms are well separated, but
        // forming a quotient of the squared distances could overflow.
        let far = w.hypot(&right, y);
        let hi = w.ln(&far);
        let lo = w.ln(&near);
        let diff = w.sub(&hi, &lo);
        w.div(&diff, &two)
    } else {
        // Away from the poles log1p retains tiny real components.
        let step = w.mul_div(&four, a, &near);
        let ratio = w.div(&step, &near);
        let log = w.ln_1p(&ratio);
        w.div(&log, &four)
    };

    // Half the argument of (1+z)/(1−z). When |x| = 1, scale both
    // coordinates by 1/|y| to avoid squaring a tiny perturbation.
    let angle = if left.is_zero() {
        w.atan2(&two.clone().with_sign(y.is_sign_negative()), &-y.abs())
    } else {
        let mut horizontal = w.mul(&left, &right);
        if !y.is_zero() && 2 * y.adjusted() + p + 4 >= horizontal.adjusted() {
            horizontal = w.fma(&-y, y, &horizontal);
        }
        let vertical = w.mul(&two, y);
        w.atan2(&vertical, &horizontal)
    };
    (re, w.div(&angle, &two))
}

/// Give small corrections room to affect the final directed rounding.
fn inverse_work(
    cx: &mut Context,
    a: &Decimal,
    y: &Decimal,
    evaluate: impl FnOnce(&mut Context) -> (Decimal, Decimal),
) -> Result<(Decimal, Decimal), ConversionError> {
    // When a coordinate is small, its linear term can land exactly
    // on a rounding boundary. Allow room for the relative quadratic
    // correction. At large radii the leading term has a similar issue.
    let mut gap = a.adjusted().unsigned_abs();
    if !y.is_zero() {
        gap = gap.max(y.adjusted().unsigned_abs());
    }
    guarded(cx, |w| {
        w.p = (w.precision() + 2 * gap.min(256) as usize).min(crate::MAX_PRECISION);
        evaluate(w)
    })
}

/// Apply the sign before the caller's directional rounding.
fn atanh(x: &Decimal, y: &Decimal, cx: &mut Context) -> Result<Z, ConversionError> {
    if x.is_zero() {
        // Scalar atan preserves the input quantum at zero.
        if y.is_zero() {
            return components(cx, |w| w.round(x), |w| w.round(y));
        }
        return components(cx, |w| w.round(x), |w| w.atan(y));
    }
    let a = x.abs();
    if y.is_zero() {
        if a == Decimal::ONE {
            return Err(ConversionError::DivisionByZero);
        }
        if a < Decimal::ONE {
            return components(cx, |w| w.atanh(x), |w| w.round(y));
        }
    }
    let (re, im) = inverse_work(cx, &a, y, |w| cartesian(w, &a, y))?;
    components(
        cx,
        |w| w.round(&re.with_sign(x.is_sign_negative())),
        |w| w.round(&im),
    )
}

impl Complex<Decimal> {
    /// Principal inverse hyperbolic tangent. On the real cuts beyond ±1,
    /// the imaginary sign selects ±π/2, including for signed zero.
    /// Composite cases use 24 to 536 guard digits where available and can differ
    /// from a single rounding of the exact value.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components, poles at ±1 and exhausted work limits.
    pub fn atanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        atanh(&self.re, &self.im, cx)
    }

    /// Principal inverse tangent in radians. On the imaginary cuts beyond
    /// ±i, the real sign selects ±π/2, including for signed zero.
    /// Uses the same staged rounding as [`Self::atanh_with`].
    ///
    /// # Errors
    ///
    /// Rejects nonfinite components, poles at ±i and exhausted work limits.
    pub fn atan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        // atan(z) = i conjugate(atanh(i conjugate(z))).
        let z = atanh(&self.im, &self.re, cx)?;
        Ok(Self::new(z.im, z.re))
    }
}
