//! Principal powers of finite complex decimals.

use super::{components, guarded_extra};
use crate::{Complex, Context, ConversionError, Decimal, Status, coeff::fits};

/// Complex decimal operands and results.
type Z = Complex<Decimal>;

/// Largest distance of either end of a nonzero coefficient from the
/// units place. A zero's quantum does not affect the phase.
const fn span(x: &Decimal) -> i64 {
    if x.is_zero() {
        0
    } else {
        let high = x.adjusted().abs();
        let low = x.exp.abs();
        if high > low { high } else { low }
    }
}

/// Evaluate exp(i p arg(z)) on an axis or diagonal in units of π.
/// The product by 0.5 retains the last digit of an odd integer even when
/// the exponent has far more significant digits than the caller requests.
fn exact_turns(z: &Z, p: &Decimal, w: &mut Context) -> (Decimal, Decimal) {
    let turns = if z.re.is_zero() {
        w.product(p, &Decimal::new(5, 1))
    } else if !z.im.is_zero() {
        let k = if z.re.is_sign_negative() { 75 } else { 25 };
        w.product(p, &Decimal::new(k, 2))
    } else if z.re.is_sign_negative() {
        p.clone()
    } else {
        Decimal::ZERO.copy_sign(p)
    };
    let negative = z.im.is_sign_negative() ^ turns.is_sign_negative();
    let angle = turns.with_sign(negative);
    (w.cos_pi(&angle), w.sin_pi(&angle))
}

/// Compute the radius and unit vector for a nonzero axis base. Rotate
/// the unit vector by q ln|z| separately so even a very large p does
/// not absorb that rotation. At unit radius the rotation vanishes.
fn on_axis(
    z: &Z,
    p: &Decimal,
    q: &Decimal,
    magnitude: &Decimal,
    w: &mut Context,
) -> Result<(Decimal, Decimal, Decimal), ConversionError> {
    let (c, s) = exact_turns(z, p, w);
    if *magnitude == Decimal::ONE {
        let r = if q.is_zero() || (z.im.is_zero() && !z.re.is_sign_negative()) {
            Decimal::ONE
        } else {
            let angle = z.arg_with(w)?;
            let log = -w.mul(q, &angle);
            w.exp(&log)
        };
        return Ok((r, c, s));
    }
    if q.is_zero() {
        return Ok((w.pow(magnitude, p), c, s));
    }
    let log = z.ln_with(w)?;
    let a = w.mul_sub_mul(p, &log.re, q, &log.im);
    let b = w.mul(q, &log.re);
    let (sin, cos) = w.sin_cos(&b);
    let x = w.mul_sub_mul(&c, &cos, &s, &sin);
    let y = w.mul_add_mul(&s, &cos, &c, &sin);
    Ok((w.exp(&a), x, y))
}

/// Principal power for nonzero bases after exact exponent dispatch.
/// Reserve digits for angular reduction and for cancellation near a cut.
fn principal(z: &Z, p: &Decimal, q: &Decimal, cx: &mut Context) -> Result<Z, ConversionError> {
    let axis = if z.im.is_zero() {
        Some(z.re.abs())
    } else if z.re.is_zero() {
        Some(z.im.abs())
    } else {
        None
    };
    let mut depth = span(q);
    if axis.as_ref() == Some(&Decimal::ONE) {
        // Only the fractional tail matters after exact turn reduction.
        if !p.is_integer() {
            depth += -p.exp;
        }
    } else {
        depth += span(p) + z.re.precision() as i64 + z.im.precision() as i64;
        if axis.is_none() {
            depth += (z.re.adjusted() - z.im.adjusted()).abs();
        }
    }
    // The sum is below 6e18 and fits in i64.
    let extra = usize::try_from(2 * i128::from(depth))
        .ok()
        .filter(|&n| cx.exact || cx.p.saturating_add(n) < Context::MAX_PRECISION - 24)
        .filter(|&n| fits(n as u64));
    let Some(extra) = extra else {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    };
    let (r, c, s) = guarded_extra(cx, extra, |w| {
        if let Some(magnitude) = axis {
            return on_axis(z, p, q, &magnitude, w);
        }
        let log = z.ln_with(w)?;
        let a = w.mul_sub_mul(p, &log.re, q, &log.im);
        if q.is_zero() && z.re.cmp_mag(&z.im).is_eq() {
            let (c, s) = exact_turns(z, p, w);
            return Ok((w.exp(&a), c, s));
        }
        let b = w.mul_add_mul(p, &log.im, q, &log.re);
        let (sin, cos) = w.sin_cos(&b);
        Ok((w.exp(&a), cos, sin))
    })??;
    components(cx, |cxt| cxt.mul(&r, &c), |cxt| cxt.mul(&r, &s))
}

impl Complex<Decimal> {
    /// Principal power with a real exponent. Exact `i32` powers use
    /// [`Self::powi_with`] and a positive half uses [`Self::sqrt_with`]
    /// for a nonzero base. A signed imaginary zero selects the side of
    /// the negative real cut. The final products use the caller's mode.
    /// Intermediate rounding can affect either component.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, zero to power zero (`Invalid`) and zero
    /// to a negative power (`DivisionByZero`) without changing flags.
    /// Working range or precision limits and final overflow return `Range`.
    /// The working precision grows with the exponents of the operands.
    pub fn powf_with(&self, p: &Decimal, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        if !p.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if p.is_integer()
            && let Ok(n) = i32::try_from(p)
        {
            return self.powi_with(n, cx);
        }
        if self.re.is_zero() && self.im.is_zero() {
            return if p.is_sign_negative() {
                Err(ConversionError::DivisionByZero)
            } else {
                let zero = cx.round(&Decimal::ZERO);
                Ok(Self::new(zero.clone(), zero))
            };
        }
        if *p == Decimal::new(5, 1) {
            return self.sqrt_with(cx);
        }
        principal(self, p, &Decimal::ZERO, cx)
    }

    /// Principal power via exp(w ln(z)). A real exponent uses
    /// [`Self::powf_with`], including for a signed imaginary zero.
    /// Working and final flags accumulate in the caller. The staged
    /// evaluation does not guarantee correct rounding.
    ///
    /// ```
    /// use numkit::{Complex, Context, Decimal};
    /// let mut cx = Context::new(16)?;
    /// let z = Complex::new(-Decimal::ONE, -Decimal::ZERO);
    /// let i = Complex::new(Decimal::ZERO, Decimal::ONE);
    /// let value = z.powc_with(&i, &mut cx)?;
    /// assert!(value.re > Decimal::ONE && value.im.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Same as [`Self::powf_with`]. A zero base with a nonreal exponent
    /// returns `Invalid` before updating flags.
    pub fn powc_with(&self, w: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        w.require_finite()?;
        if w.im.is_zero() {
            return self.powf_with(&w.re, cx);
        }
        if self.re.is_zero() && self.im.is_zero() {
            return Err(ConversionError::Invalid);
        }
        principal(self, &w.re, &w.im, cx)
    }
}
