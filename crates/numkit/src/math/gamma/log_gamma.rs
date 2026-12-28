//! Logarithm of the magnitude of real gamma, with a separate sign.

use super::{GAMMA_PRECISION, Work};
use crate::{Context, Decimal, DecimalOperand, Status};

impl Work {
    /// Keep large decimal exponents outside the fixed-point workspace.
    /// At either extreme the omitted terms lie within the guard digits.
    fn log_gamma_estimate(
        &self,
        x: &Decimal,
        work_limit: Option<usize>,
    ) -> Option<(Decimal, bool)> {
        let n = self.places as i64;
        let e = x.adjusted();
        if e <= -n {
            // ln|Γ(x)| = −ln|x| + O(x) on either side of zero.
            return Some((self.decimal(&-self.ln(x)), x.neg));
        }
        if e >= n {
            // The leading Stirling term is ±|x|(ln|x|−1). For a negative
            // noninteger the reflected sine also contributes at most
            // the input digit count times ln(10) in absolute value.
            let m = self.fixed(&Context::mantissa(x));
            let leading = self.mul(&m, &(self.ln(x) - self.one()));
            let mut value = self.decimal(&leading).with_sign(x.neg);
            value.exp += e;
            let negative = x.neg && !x.coeff.discard(-x.exp, false).0.odd();
            return Some((value, negative));
        }
        if !x.neg && (-1..=0).contains(&e) && x.precision() > self.places / 2 {
            // Near 1 and 2, ln Γ(k+d) vanishes linearly in d. Move a
            // very small displacement up to half the working precision
            // and undo that shift after evaluation. For k = 2 use
            // ln Γ(2+h) = ln Γ(1+h) + h + O(h²).
            let two = *x > Decimal::new(15, 1);
            let k = Decimal::from(if two { 2 } else { 1 });
            let mut exact = Context::UNLIMITED;
            let mut h = exact.sub(x, &k);
            if !h.is_finite() || h.is_zero() || exact.status().contains(Status::INEXACT) {
                return None;
            }
            let shift = -h.adjusted() - n / 2;
            if shift > 0 {
                h.exp += shift;
                let h = self.fixed(&h);
                let mut log = self.log_gamma_one_plus(h.clone(), &self.pi(), &self.ln10());
                if two {
                    log += h;
                }
                let mut value = self.decimal(&log);
                value.exp -= shift;
                return Some((value, false));
            }
        }
        let (log, neg) = self.gamma_log(x, work_limit)?;
        Some((self.decimal(&log), neg))
    }
}

impl Context {
    /// Return `(ln|Γ(x)|, sign Γ(x))`. The sign is +1 or −1, or 0 when
    /// the first component is NaN. It is independent of the logarithm's sign.
    ///
    /// At ±0 the result is `(+∞, ±1)` with division by zero.
    /// Negative integers and negative infinity
    /// signal invalid operation. The logarithm is zero at one and two.
    ///
    /// Other finite results use guard digits and the context rounding mode.
    /// Exact contexts, precision above the work budget, failed reflection or unresolved
    /// cancellation signal [`Status::INSUFFICIENT_STORAGE`]. Rounding is
    /// approximate.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// let (log, sign) = cx.log_gamma(&Decimal::new(-5, 1));
    /// assert_eq!(log.to_string(), "1.265512123");
    /// assert_eq!(sign, -1);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn log_gamma(&mut self, x: &impl DecimalOperand) -> (Decimal, i8) {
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
        if self.exact || self.p > self.budget(GAMMA_PRECISION) {
            return (self.limit(), 0);
        }
        for places in [self.p + 48, 2 * self.p + 96, 3 * self.p + 640] {
            if places > self.math_places() {
                break;
            }
            let Some((mut z, negative)) = Work::new(places).log_gamma_estimate(&x, self.work_limit)
            else {
                break;
            };
            // Require enough significant digits after cancellation. A
            // large argument multiplies the error of its logarithm, so
            // discard low digits beyond the reliable precision first.
            if z.precision() < self.p + 24 {
                continue;
            }
            let cut = z.precision().saturating_sub(places - 12) as i64;
            if cut > 0 {
                z.coeff = z.coeff.discard(cut, false).0;
                z.exp += cut;
            }
            if self.certain(&z) {
                let log = self.approximate(z, false);
                let sign = if log.is_nan() {
                    0
                } else if negative {
                    -1
                } else {
                    1
                };
                return (log, sign);
            }
        }
        (self.limit(), 0)
    }
}
