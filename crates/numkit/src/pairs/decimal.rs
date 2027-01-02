//! Finite complex arithmetic at an explicit decimal precision.

mod functions;
mod power;

use alloc::{vec, vec::Vec};
use core::cmp::Ordering;

use crate::{
    Complex, Context, ConversionError, Decimal, Rounding, Small, Status, interval::directed,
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

/// A nonempty sum of one or two exact terms. Two terms are far apart, so
/// that their sum has a long run of zeros or nines. Exponents can exceed
/// even the public Decimal range until the final division or square root.
struct Sum {
    /// One term, or two across a long gap.
    terms: Vec<Decimal>,
    /// Exponent of the exact sum.
    exp: i64,
}

/// Form a*b + c*d without rounding either product. Add the products unless
/// more than about 2p digits separate them.
fn products(
    cx: &mut Context,
    a: &Decimal,
    b: &Decimal,
    c: &Decimal,
    d: &Decimal,
) -> Result<Sum, ConversionError> {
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
    let exp = x.exp.min(y.exp);
    if y.adjusted() > x.adjusted() {
        core::mem::swap(&mut x, &mut y);
    }
    if !cx.exact && x.exp - y.adjusted() > 2 * cx.p as i64 + 8 {
        let terms = vec![x, y];
        return Ok(Sum { terms, exp });
    }
    let Some(sum) = add(x, y, cx.rounding) else {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    };
    Ok(Sum {
        terms: vec![sum],
        exp,
    })
}

/// Add exactly after removing the common power of ten. The difference of
/// two product exponents still fits i64.
fn add(mut x: Decimal, mut y: Decimal, mode: Rounding) -> Option<Decimal> {
    let e = x.exp.min(y.exp);
    x.exp -= e;
    y.exp -= e;
    let mut sum = Context::UNLIMITED.with_rounding(mode).add(&x, &y);
    if !sum.is_finite() {
        return None;
    }
    sum.exp += e;
    Some(sum)
}

/// Sign of an exact sum of at most four terms. Add the two leading terms
/// only if they overlap, so no gap is filled with zeros.
fn sign(mut terms: Vec<Decimal>) -> Option<Ordering> {
    loop {
        terms.retain(|x| !x.is_zero());
        terms.sort_by_key(|x| core::cmp::Reverse(x.adjusted()));
        let mut rest = terms.into_iter();
        let Some(x) = rest.next() else {
            return Some(Ordering::Equal);
        };
        let side = if x.neg {
            Ordering::Less
        } else {
            Ordering::Greater
        };
        let Some(y) = rest.next() else {
            return Some(side);
        };
        // Each other term is below 10^(adj(y)+1).
        if x.exp > y.adjusted() + 1 {
            return Some(side);
        }
        terms = vec![add(x, y, Rounding::HalfEven)?];
        terms.extend(rest);
    }
}

impl Sum {
    /// The leading term. It is within a relative 10^-(2p+8) of the sum.
    fn lead(&self) -> Option<&Decimal> {
        self.terms.first()
    }

    /// Square root in the context, for a sum of two squares.
    fn sqrt(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let Some(x) = self.lead() else {
            return Err(ConversionError::Invalid);
        };
        if self.terms.len() == 1 {
            return directed(cx, cx.rounding, |c| c.sqrt_round(x, c.rounding));
        }
        // Squares of values and midpoints have at most 2p+2 digits. None
        // lies within 10^-(2p+5) quanta of x except possibly x itself.
        let k = 2 * cx.p + 5;
        let norm = Decimal::raw(false, x.coeff.scale(k).add(&Small(1)), x.exp - k as i64);
        directed(cx, cx.rounding, |c| c.sqrt_round(&norm, c.rounding))
    }

    /// Quotient by a positive sum, rounded once.
    fn div(&self, rhs: &Self, cx: &mut Context) -> Decimal {
        let (Some(n), Some(d)) = (self.lead(), rhs.lead()) else {
            return cx.invalid();
        };
        if self.terms.len() == 1 && rhs.terms.len() == 1 {
            return cx.div(n, d);
        }
        if n.is_zero() {
            return cx.div(n, &Decimal::raw(false, Small(1), rhs.exp));
        }
        // The estimate is within 10^-(p+9) of the quotient. The nearest
        // number of p+1 digits is the only value or midpoint that can lie
        // between them. Compare it with the quotient exactly.
        let mut near = Context {
            p: cx.p + 12,
            ..Context::DEFAULT
        };
        let ratio = near.div(
            &Decimal::raw(n.neg, n.coeff.clone(), 0),
            &Decimal::raw(false, d.coeff.clone(), 0),
        );
        near.p = cx.p + 1;
        let mut cut = near.round(&ratio);
        cut.exp += n.exp - d.exp;
        let mut exact = Context::UNLIMITED;
        let mut terms = self.terms.clone();
        terms.extend(rhs.terms.iter().map(|d| -exact.product(&cut, d)));
        let Some(side) = sign(terms) else {
            return cx.limit();
        };
        if side.is_eq() {
            // An exact quotient prefers the difference of the exponents.
            // Zeros past p + 1 digits only signal the rounding.
            let zeros = cut.trailing_zeros();
            let (m, e) = (
                cut.coeff.discard(zeros as i64, false).0,
                cut.exp + zeros as i64,
            );
            let pad = (e - self.exp + rhs.exp).clamp(0, cx.p as i64 + 2);
            return cx.finish(Decimal::raw(cut.neg, m.scale(pad as usize), e - pad), false);
        }
        // Extend the cut to p+4 digits to step off it.
        let pad = cx.p + 4 - cut.precision();
        let wide = cut.coeff.scale(pad);
        let m = if side.is_gt() == cut.neg {
            wide.sub(&Small(1))
        } else {
            wide.add(&Small(1))
        };
        cx.finish(Decimal::raw(cut.neg, m, cut.exp - pad as i64), false)
    }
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

    /// Magnitude rounded once in the caller's rounding mode. The exact
    /// sum of squares need not fit the caller's exponent range.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for a nonfinite component and
    /// [`ConversionError::Range`] for overflow or an exact sum that exceeds
    /// memory in [`Context::UNLIMITED`]. An irrational root in
    /// [`Context::UNLIMITED`] returns [`ConversionError::Invalid`].
    pub fn abs_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        self.require_finite()?;
        let real_zero = self.re.is_zero();
        let imaginary_zero = self.im.is_zero();
        // Hypot rounds axis values directly. A one-word exponent gap
        // adds at most two words of alignment to the squares. For inline
        // operands and a short context, even a large gap is bounded.
        if !cx.is_exact()
            && (real_zero
                || imaginary_zero
                || self.re.exp.abs_diff(self.im.exp) <= 19
                || cx.p <= 38 && matches!((&self.re.coeff, &self.im.coeff), (Small(_), Small(_))))
        {
            // Hypot keeps its first operand's quantum when both are zero.
            let (a, b) = if real_zero && imaginary_zero && self.im.exp < self.re.exp {
                (&self.im, &self.re)
            } else {
                (&self.re, &self.im)
            };
            return directed(cx, cx.rounding, |c| c.hypot(a, b));
        }
        // Preserve the bounded gap and fallible alignment for wide sums.
        let norm = products(cx, &self.re, &self.re, &self.im, &self.im)?;
        norm.sqrt(cx)
    }

    /// Divide with one rounding per component. Form both components of
    /// `self * conj(other)` and the squared magnitude of `other` exactly
    /// before either division. A real or purely imaginary divisor uses
    /// scalar division directly, preserving the signs of zero numerators.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and a zero divisor. Overflow returns
    /// [`ConversionError::Range`], as do exact sums that exceed memory in
    /// [`Context::UNLIMITED`]. A repeating quotient in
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
        components(cx, |c| re.div(&norm, c), |c| im.div(&norm, c))
    }
}
