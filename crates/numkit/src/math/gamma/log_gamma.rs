//! Logarithm of the magnitude of real gamma, with a separate sign.

use super::Function;
use crate::{Context, Decimal, Operand, Status};

impl Context {
    /// Return `(ln|Γ(x)|, sign Γ(x))`. The sign is +1 or −1, or 0 when
    /// the first component is NaN. It is independent of the logarithm's sign.
    ///
    /// At ±0 the result is `(+∞, ±1)` with division by zero.
    /// Negative integers and negative infinity
    /// signal invalid operation. The logarithm is zero at one and two.
    ///
    /// Other finite results use directed enclosures. An exact context or
    /// unrepresentable workspace signals [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// let (log, sign) = cx.log_gamma(&Decimal::new(-5, 1));
    /// assert_eq!(log.to_string(), "1.265512123");
    /// assert_eq!(sign, -1);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn log_gamma(&mut self, x: &impl Operand) -> (Decimal, i8) {
        let x = x.as_decimal();
        if let Some(q) = self.nan(&[&x]) {
            return (q, 0);
        }
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return (Decimal::INFINITY, if x.neg { -1 } else { 1 });
        }
        if x.neg && (x.is_infinite() || x.is_integer()) {
            return (self.invalid(), 0);
        }
        if x.is_infinite() {
            return (Decimal::INFINITY, 1);
        }
        if *x == Decimal::ONE || *x == Decimal::from(2) {
            return (self.round(&Decimal::ZERO), 1);
        }
        if !self.refinable() {
            return (self.limit(), 0);
        }
        // Stirling gives ln Γ(x) > x (ln x - 2) here. At the
        // smallest such x, ln x - 2 > 10^18.
        if !x.neg && x.adjusted() >= crate::MAX_EXPONENT - 17 {
            return (self.extreme(false, true), 1);
        }
        self.directed_gamma(&x, Function::Log)
    }
}
