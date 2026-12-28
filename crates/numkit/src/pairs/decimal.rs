//! Finite complex arithmetic at an explicit decimal precision.

mod functions;
mod power;

use crate::{
    Complex, Context, ConversionError, Decimal, MAX_PRECISION, Status, interval::directed,
};

/// A failed component must not hide flags from the other component.
/// Each evaluation starts with fresh flags and merges them into the caller.
fn components(
    cx: &mut Context,
    real: impl FnOnce(&mut Context) -> Decimal,
    imaginary: impl FnOnce(&mut Context) -> Decimal,
) -> Result<Complex<Decimal>, ConversionError> {
    let re = directed(cx, cx.rounding, real);
    let im = directed(cx, cx.rounding, imaginary);
    Ok(Complex::new(re?, im?))
}

/// Compute a*b + c*d without rounding either product or the sum. Remove
/// the common power of ten before adding, since each product's exponent
/// can exceed even the public Decimal range. The restored exponent stays
/// internal until the final division or square root. The difference of
/// two such exponents still fits i64.
fn products(
    cx: &mut Context,
    a: &Decimal,
    b: &Decimal,
    c: &Decimal,
    d: &Decimal,
) -> Result<Decimal, ConversionError> {
    let mut exact = Context::UNLIMITED.with_rounding(cx.rounding);
    let mut x = exact.product(a, b);
    let mut y = exact.product(c, d);
    // A zero term does not force an arbitrarily long string of trailing
    // zeros onto a nonzero term. Keep both signs for exact cancellation.
    if x.is_zero() && y.is_zero() {
        let e = x.exp.min(y.exp);
        x.exp = e;
        y.exp = e;
    } else if x.is_zero() {
        x.exp = y.exp;
    } else if y.is_zero() {
        y.exp = x.exp;
    }
    let e = x.exp.min(y.exp);
    if x.adjusted().max(y.adjusted()) - e >= MAX_PRECISION as i64 {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    }
    x.exp -= e;
    y.exp -= e;
    let mut sum = exact.add(&x, &y);
    if !sum.is_finite() {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    }
    sum.exp += e;
    Ok(sum)
}

/// Checked operations on finite decimal components. Each result component
/// uses the precision, rounding and exponent limits of the supplied context.
/// Both components contribute to its accumulated flags, including when a
/// final rounding overflows. Settings and traps are unchanged. Nonfinite
/// inputs and zero divisors fail before arithmetic and leave flags unchanged.
///
/// ```
/// use numkit::{Complex, Context, Decimal, Rounding};
/// let z = Complex::new(Decimal::from(3), Decimal::from(4));
/// let mut cx = Context::new(6)?.with_rounding(Rounding::Floor);
/// assert_eq!(z.abs_with(&mut cx)?, Decimal::from(5));
/// let q = z.div_with(&z, &mut cx)?;
/// assert_eq!(q.re, Decimal::ONE);
/// assert!(q.im.is_zero());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
impl Complex<Decimal> {
    /// Reject unsupported special values before updating the context.
    const fn require_finite(&self) -> Result<(), ConversionError> {
        if self.re.is_finite() && self.im.is_finite() {
            Ok(())
        } else {
            Err(ConversionError::NonFinite)
        }
    }

    /// Add the real and imaginary components independently.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, overflow and exhausted precision.
    pub fn add_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        other.require_finite()?;
        components(
            cx,
            |c| c.add(&self.re, &other.re),
            |c| c.add(&self.im, &other.im),
        )
    }

    /// Subtract the real and imaginary components independently.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, overflow and exhausted precision.
    pub fn sub_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        other.require_finite()?;
        components(
            cx,
            |c| c.sub(&self.re, &other.re),
            |c| c.sub(&self.im, &other.im),
        )
    }

    /// Multiply with one rounding per component. The two products in
    /// each component are combined before the context limits apply.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, overflow and exhausted precision.
    pub fn mul_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        other.require_finite()?;
        components(
            cx,
            |c| c.mul_sub_mul(&self.re, &other.re, &self.im, &other.im),
            |c| c.mul_add_mul(&self.re, &other.im, &self.im, &other.re),
        )
    }

    /// Squared magnitude, rounding only the sum of the two squares.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, overflow and exhausted precision.
    pub fn norm_sqr_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        self.require_finite()?;
        directed(cx, cx.rounding, |c| {
            c.mul_add_mul(&self.re, &self.re, &self.im, &self.im)
        })
    }

    /// Magnitude using [`Context::sqrt_round`] with the caller's rounding
    /// mode. The exact sum of squares need not fit the caller's exponent range.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for a nonfinite component and
    /// [`ConversionError::Range`] for overflow or an exact sum requiring
    /// more than [`MAX_PRECISION`] aligned digits. An irrational root in
    /// [`Context::UNLIMITED`] returns [`ConversionError::Invalid`].
    pub fn abs_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        self.require_finite()?;
        let norm = products(cx, &self.re, &self.re, &self.im, &self.im)?;
        directed(cx, cx.rounding, |c| c.sqrt_round(&norm, c.rounding))
    }

    /// Divide with one rounding per component. Form both components of
    /// `self * conj(other)` and the squared magnitude of `other` exactly
    /// before either division. A real or purely imaginary divisor uses
    /// scalar division directly, preserving the signs of zero numerators.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and a zero divisor. Overflow and products
    /// or sums requiring more than [`MAX_PRECISION`] aligned digits return
    /// [`ConversionError::Range`]. A repeating quotient in
    /// [`Context::UNLIMITED`] returns [`ConversionError::Invalid`].
    pub fn div_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        other.require_finite()?;
        if other.im.is_zero() {
            if other.re.is_zero() {
                return Err(ConversionError::DivisionByZero);
            }
            return components(
                cx,
                |c| c.div(&self.re, &other.re),
                |c| c.div(&self.im, &other.re),
            );
        }
        if other.re.is_zero() {
            return components(
                cx,
                |c| c.div(&self.im, &other.im),
                |c| c.div(&(-&self.re), &other.im),
            );
        }
        let norm = products(cx, &other.re, &other.re, &other.im, &other.im)?;
        let re = products(cx, &self.re, &other.re, &self.im, &other.im)?;
        let im = products(cx, &self.im, &other.re, &self.re, &(-&other.im))?;
        components(cx, |c| c.div(&re, &norm), |c| c.div(&im, &norm))
    }
}
