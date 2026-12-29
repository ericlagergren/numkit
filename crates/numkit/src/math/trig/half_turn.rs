//! Trigonometric functions in half turns.
use crate::{Context, Decimal, Operand};

impl Context {
    /// Tangent of π times x. Integers give signed zero and half-integers
    /// give signed infinity with division by zero. The sign in both cases
    /// is that of x, reversed for odd integer parts of |x|. Infinite
    /// arguments signal invalid operation. Other results use guard digits.
    pub fn tan_pi(&mut self, x: &impl Operand) -> Decimal {
        self.tan_pi_certified(&x.as_decimal())
    }

    /// Normalized sinc, sin(πx)/(πx), with the removable singularity set
    /// to one. Nonzero integers give positive zero. Infinite arguments
    /// signal invalid operation. Other results use guard digits.
    pub fn sinc_pi(&mut self, x: &impl Operand) -> Decimal {
        self.sinc_pi_certified(&x.as_decimal())
    }

    /// Principal inverse sine divided by π, in [−½, ½]. Both signs of
    /// zero are preserved. Magnitudes above one signal invalid operation.
    /// Inexact results use guard digits.
    pub fn asin_pi(&mut self, x: &impl Operand) -> Decimal {
        self.asin_pi_certified(&x.as_decimal())
    }

    /// Principal inverse cosine divided by π, in [0, 1]. Magnitudes
    /// above one signal invalid operation. Inexact results use guard digits.
    pub fn acos_pi(&mut self, x: &impl Operand) -> Decimal {
        self.acos_pi_certified(&x.as_decimal())
    }

    /// Principal inverse tangent divided by π. Infinities give ±½.
    /// Inexact results use guard digits.
    pub fn atan_pi(&mut self, x: &impl Operand) -> Decimal {
        self.atan_pi_certified(&x.as_decimal())
    }

    /// Polar angle divided by π, in [−1, 1]. Signed zeros distinguish
    /// the two sides of the negative axis. Axes and diagonals, including
    /// infinite arguments, round directly from exact fractions. Other
    /// results use guard digits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::DEFAULT;
    /// let angle = cx.atan2_pi(&Decimal::ONE, &-Decimal::ONE);
    /// assert_eq!(angle, Decimal::new(75, 2));
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan2_pi(&mut self, y: &impl Operand, x: &impl Operand) -> Decimal {
        self.atan2_pi_certified(&y.as_decimal(), &x.as_decimal())
    }
}
