//! Cartesian trigonometric and hyperbolic functions with explicit rounding.

use super::{Complex, Context, ConversionError, Decimal, components, guarded, guarded_extra};

/// A complex value with arbitrary-precision decimal coordinates.
type Z = Complex<Decimal>;

/// Circular sine, circular cosine, or the conjugate of circular cosine.
/// Exchanging the inputs transforms the last case into hyperbolic cosine.
#[derive(Clone, Copy)]
enum Product {
    /// Circular sine.
    Sin,
    /// Circular cosine with negative imaginary product.
    Cos,
    /// Hyperbolic cosine with the coordinates exchanged.
    Cosh,
}

/// Form the signed factors before the final two products. On each
/// axis the nonzero component uses the caller's scalar rounding directly.
fn product(
    x: &Decimal,
    y: &Decimal,
    function: Product,
    cx: &mut Context,
) -> Result<Z, ConversionError> {
    let sine = matches!(function, Product::Sin);
    let negate = matches!(function, Product::Cos);
    if x.is_zero() {
        if sine {
            return components(cx, |w| w.round(x), |w| w.sinh(y));
        }
        let sign = x.is_sign_negative() ^ y.is_sign_negative() ^ negate;
        let zero = Decimal::ZERO.with_sign(sign);
        if y.is_zero() {
            return components(cx, |w| w.round(&Decimal::ONE), |w| w.round(&zero));
        }
        return components(cx, |w| w.cosh(y), |w| w.round(&zero));
    }
    if y.is_zero() {
        let factor = guarded(cx, |w| if sine { w.cos(x) } else { w.sin(x) })?;
        let sign = factor.is_sign_negative() ^ y.is_sign_negative() ^ negate;
        let zero = Decimal::ZERO.with_sign(sign);
        return components(
            cx,
            |w| if sine { w.sin(x) } else { w.cos(x) },
            |w| w.round(&zero),
        );
    }
    // Near a circular extremum both cosh(y) and sinh(y)/y can
    // differ from one only at relative order y². Preserve those
    // corrections for directed products within a bounded budget.
    // At |x| = |y| near zero the quadratic terms of cos(x) cosh(y)
    // and sin(x) sinh(y) / (x y) cancel. Retain the fourth-order term
    // when the two magnitudes occupy the same or adjacent decades.
    let order = if !sine && x.adjusted().abs_diff(y.adjusted()) <= 1 {
        4
    } else {
        2
    };
    let extra = (order * (-y.adjusted()).clamp(0, 64) as usize).min(128);
    let ((s, c), h, k) = guarded_extra(cx, extra, |w| (w.sin_cos(x), w.sinh(y), w.cosh(y)))?;
    let (a, b) = match function {
        Product::Sin => (s, c),
        Product::Cos => (c, -s),
        Product::Cosh => (c, s),
    };
    components(cx, |w| w.mul(&a, &k), |w| w.mul(&b, &h))
}

/// Divide the numerator and denominator by the larger of |cos x|
/// and |sinh y|. This retains the small denominator near a pole and
/// avoids squaring a large hyperbolic sine.
fn tangent(x: &Decimal, y: &Decimal, cx: &mut Context) -> Result<Z, ConversionError> {
    if y.is_zero() {
        if x.is_zero() {
            return components(cx, |w| w.round(x), |w| w.round(y));
        }
        return components(cx, |w| w.tan(x), |w| w.round(y));
    }
    if x.is_zero() {
        return components(cx, |w| w.round(x), |w| w.tanh(y));
    }
    // Both components approach the input with a relative correction
    // of order max(|x|, |y|)^2 near the origin.
    let extra = 2 * (-x.adjusted().max(y.adjusted())).clamp(0, 64) as usize;
    let (real, imag, denominator) = guarded_extra(cx, extra, |w| {
        let (s, c) = w.sin_cos(x);
        let h = w.sinh(y);
        let k = w.cosh(y);
        let circular = c.cmp_mag(&h).is_ge();
        let (a, b) = if circular { (&c, &h) } else { (&h, &c) };
        let ratio = w.div(b, a);
        // The relative correction is ratio². Avoid aligning the
        // multiply-add across an arbitrarily large exponent gap.
        let d = if ratio.is_zero()
            || (ratio.is_finite() && ratio.adjusted() < -(w.precision() as i64))
        {
            a.clone()
        } else {
            w.fma(b, &ratio, a)
        };
        if circular {
            (s, w.mul(&k, &ratio), d)
        } else {
            (w.mul(&s, &ratio), k, d)
        }
    })?;
    components(
        cx,
        |w| w.div(&real, &denominator),
        |w| w.div(&imag, &denominator),
    )
}

/// Exchange the real and imaginary coordinates without rounding.
fn swapped(z: Z) -> Z {
    Z::new(z.im, z.re)
}

impl Complex<Decimal> {
    /// Sine in radians, `sin(x) cosh(y) + i cos(x) sinh(y)`.
    /// Intermediate scalar functions round with guard digits. The
    /// products use the caller's rounding mode and exponent limits.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, overflow and exhausted scalar work limits.
    pub fn sin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        product(&self.re, &self.im, Product::Sin, cx)
    }

    /// Cosine in radians, `cos(x) cosh(y) − i sin(x) sinh(y)`.
    /// The minus sign is applied before rounding the imaginary product.
    ///
    /// # Errors
    ///
    /// As for [`Self::sin_with`].
    pub fn cos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        product(&self.re, &self.im, Product::Cos, cx)
    }

    /// Tangent in radians. Uses the scaled sum of squares
    /// `cos²(x) + sinh²(y)` near the poles. On the real axis use the
    /// scalar tangent and preserve the imaginary zero.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, overflow, intermediate underflow
    /// outside the full decimal range and exhausted scalar work limits.
    pub fn tan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        tangent(&self.re, &self.im, cx)
    }

    /// Hyperbolic sine, `sinh(x) cos(y) + i cosh(x) sin(y)`.
    ///
    /// # Errors
    ///
    /// As for [`Self::sin_with`].
    pub fn sinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        product(&self.im, &self.re, Product::Sin, cx).map(swapped)
    }

    /// Hyperbolic cosine, `cosh(x) cos(y) + i sinh(x) sin(y)`.
    ///
    /// # Errors
    ///
    /// As for [`Self::sin_with`].
    pub fn cosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        product(&self.im, &self.re, Product::Cosh, cx)
    }

    /// Hyperbolic tangent using [`Self::tan_with`] with both input and
    /// output coordinates exchanged. Preserves the real zero on the
    /// imaginary axis.
    ///
    /// # Errors
    ///
    /// As for [`Self::tan_with`].
    pub fn tanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        tangent(&self.im, &self.re, cx).map(swapped)
    }
}
