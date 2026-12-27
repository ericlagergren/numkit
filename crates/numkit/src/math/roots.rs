//! Integer certificates for real roots. See docs/math/roots.md.

use super::MATH_PLACES;
use crate::{BigUint, Context, Decimal, DecimalOperand, Small};

/// Bound the degree independently of the radicand size. Integer Newton
/// iteration can take many steps at high degrees.
const MAX_DEGREE: u32 = 1024;

impl Context {
    /// Correctly round the real nth root of `x` in the context's mode.
    /// Exact roots prefer the input exponent divided by `n`, rounded
    /// toward negative infinity. Zeros preserve their sign.
    ///
    /// A zero degree or an even root of a negative nonzero value signals
    /// [`crate::Status::INVALID_OPERATION`]. An exact context also rejects
    /// irrational results. NaNs propagate as usual.
    ///
    /// For finite nonzero inputs the degree is limited to 1024. Finite
    /// precision and integer radicands are limited to 100,000 decimal
    /// digits, including scaling. Exceeding a limit returns a quiet NaN
    /// with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.nth_root(&Decimal::from(-32), 5), Decimal::from(-2));
    /// assert_eq!(cx.nth_root(&Decimal::from(2), 4), Decimal::new(1189, 3));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn nth_root(&mut self, x: &impl DecimalOperand, n: u32) -> Decimal {
        self.real_root(&x.as_decimal(), n, false)
    }

    /// Correctly round the reciprocal of the real nth root of `x`.
    /// No intermediate root is rounded. Signed zeros give signed infinities
    /// and [`crate::Status::DIVISION_BY_ZERO`]. Valid infinite inputs give
    /// signed zeros as in [`Self::div`]. An exact context rejects a
    /// nonterminating reciprocal.
    ///
    /// Other domains and limits follow [`Self::nth_root`]. The 100,000
    /// digit limit includes the power of ten used for an irrational
    /// reciprocal. Perfect powers use ordinary division by the exact root.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(3)?;
    /// assert_eq!(cx.recip_nth_root(&Decimal::from(16), 4), Decimal::new(5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn recip_nth_root(&mut self, x: &impl DecimalOperand, n: u32) -> Decimal {
        self.real_root(&x.as_decimal(), n, true)
    }

    /// Split |x| = M * 10^(n*e) so M is an integer and e is the
    /// preferred exponent. A rational nth root of M must be integral.
    fn real_root(&mut self, x: &Decimal, n: u32, reciprocal: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if n == 0 || (x.neg && !x.is_zero() && n.is_multiple_of(2)) {
            return self.invalid();
        }
        let e = x.exp.div_euclid(i64::from(n));
        if x.is_zero() || x.is_infinite() {
            return if reciprocal {
                self.div(&Decimal::ONE, x)
            } else if x.is_zero() {
                self.finish(Decimal::raw(x.neg, Small(0), e), false)
            } else {
                x.clone()
            };
        }
        if n > MAX_DEGREE || (!self.exact && self.p > MATH_PLACES) {
            return self.limit();
        }
        let pad = x.exp.rem_euclid(i64::from(n)) as usize;
        if x.precision() > MATH_PLACES - pad {
            return self.limit();
        }
        let digits = x.precision() + pad;
        let m = x.coeff.scale(pad).big();
        let root = m.nth_root(n);
        if root.pow(n) == m {
            let exact = Decimal::raw(x.neg, root.into(), e);
            return if reciprocal {
                self.div(&Decimal::ONE, &exact)
            } else {
                self.finish(exact, false)
            };
        }
        if self.exact {
            return self.invalid();
        }

        // Both remaining answers are irrational. Extract at least p+1
        // digits, then a nonzero sticky tail distinguishes every tie.
        let width = digits.div_ceil(n as usize);
        let (q, exp) = if reciprocal {
            // 10^(width-1) < root(M) < 10^width. Dividing before
            // taking the integer root preserves its floor.
            let shift = self.p + width;
            let k = shift * n as usize;
            if k >= MATH_PLACES {
                return self.limit();
            }
            let ratio = BigUint::from(10u8).pow(k as u32) / m;
            (ratio.nth_root(n), -e - shift as i64)
        } else if width > self.p {
            (root, e)
        } else {
            let shift = self.p + 1 - width;
            let k = shift * n as usize;
            if digits + k > MATH_PLACES {
                return self.limit();
            }
            let scaled = m * BigUint::from(10u8).pow(k as u32);
            (scaled.nth_root(n), e - shift as i64)
        };
        self.finish(Decimal::raw(x.neg, q.into(), exp), true)
    }
}
