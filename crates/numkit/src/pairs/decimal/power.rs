//! Integer powers with an explicit decimal context.

use core::cmp::Ordering;

use super::components;
use crate::{Complex, Context, ConversionError, Decimal, Status};

/// Raise a finite, nonzero base to a nonzero integer power. The leading
/// one bit initializes the accumulator. Each remaining bit contributes
/// one square and, for a set bit, one multiplication by the base.
fn power(
    z: &Complex<Decimal>,
    n: i32,
    work: &mut Context,
) -> Result<Complex<Decimal>, ConversionError> {
    let reciprocal;
    let base = if n < 0 {
        reciprocal = Complex::new(Decimal::ONE, Decimal::ZERO).div_with(z, work)?;
        &reciprocal
    } else {
        z
    };
    let k = n.unsigned_abs();
    let mut value = base.clone();
    for bit in (0..k.ilog2()).rev() {
        value = value.mul_with(&value, work)?;
        if k & (1 << bit) != 0 {
            value = value.mul_with(base, work)?;
        }
    }
    Ok(value)
}

impl Complex<Decimal> {
    /// Raise a finite complex decimal to a signed integer power.
    ///
    /// Negative powers take the reciprocal first. A single reciprocal or
    /// square uses the caller's context directly. Longer computations use
    /// repeated squaring with up to 24 extra digits, nearest-even rounding
    /// and the full decimal exponent range. The caller's mode and exponent
    /// limits apply to the final components. These staged results can differ
    /// from rounding the exact power once, even in directed modes.
    ///
    /// Working and final flags accumulate without changing settings or traps.
    /// An exact context stays exact, subject to the work budget.
    ///
    /// ```
    /// use numkit::{Complex, Context, Decimal};
    /// let z = Complex::new(Decimal::ONE, Decimal::ONE);
    /// let mut cx = Context::new(12)?;
    /// let w = z.powi_with(-2, &mut cx)?;
    /// assert!(w.re.is_zero());
    /// assert_eq!(w.im, Decimal::new(-5, 1));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Without changing flags, rejects nonfinite components, zero to
    /// power zero (`Invalid`) and zero to a negative power (`DivisionByZero`).
    /// Overflow, working underflow and exhausted precision return `Range`.
    /// A repeating reciprocal in [`Context::UNLIMITED`] returns `Invalid`.
    pub fn powi_with(&self, n: i32, cx: &mut Context) -> Result<Self, ConversionError> {
        self.require_finite()?;
        let one = Self::new(Decimal::ONE, Decimal::ZERO);
        let value = if self.re.is_zero() && self.im.is_zero() {
            match n.cmp(&0) {
                Ordering::Less => return Err(ConversionError::DivisionByZero),
                Ordering::Equal => return Err(ConversionError::Invalid),
                Ordering::Greater => Self::new(Decimal::ZERO, Decimal::ZERO),
            }
        } else {
            match n {
                -1 => return one.div_with(self, cx),
                0 => one,
                1 => self.clone(),
                2 => return self.mul_with(self, cx),
                _ => {
                    let mut work = Context {
                        p: cx.precision() + 24,
                        exact: cx.exact,
                        work_limit: cx.work_limit,
                        ..Context::DEFAULT
                    };
                    let result = power(self, n, &mut work);
                    let flags = work.status();
                    cx.raise(flags);
                    if flags.intersects(Status::UNDERFLOW) {
                        return Err(ConversionError::Range);
                    }
                    result?
                }
            }
        };
        components(cx, |c| c.round(&value.re), |c| c.round(&value.im))
    }
}
