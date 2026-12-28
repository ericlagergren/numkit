//! Integer certificates for real roots. See docs/math/roots.md.

mod reverse;

use num_integer::Integer;

use crate::{Coeff, Context, Decimal, DecimalOperand, MAX_EXPONENT, Small, coeff::ten};

/// Bound the degree independently of the radicand size. Integer Newton
/// iteration can take many steps at high degrees.
const DEFAULT_DEGREE: usize = 1024;

impl Context {
    /// Correctly round the real nth root of `x` in the context's mode.
    /// Exact roots prefer the input exponent divided by `n`, rounded
    /// toward negative infinity. Zeros preserve their sign.
    ///
    /// A zero degree or an even root of a negative nonzero value signals
    /// [`crate::Status::INVALID_OPERATION`]. An exact context also rejects
    /// irrational results. NaNs propagate as usual.
    ///
    /// The default budgets are 1024 for the degree and 100,000 decimal digits
    /// for precision and scaled radicands. [`Self::with_work_limit`] overrides
    /// both budgets. Exceeding a limit returns a quiet NaN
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
        self.root_power(&x.as_decimal(), 1, n, false)
    }

    /// Correctly round the reciprocal of the real nth root of `x`.
    /// No intermediate root is rounded. Signed zeros give signed infinities
    /// and [`crate::Status::DIVISION_BY_ZERO`]. Valid infinite inputs give
    /// signed zeros as in [`Self::div`]. An exact context rejects a
    /// nonterminating reciprocal.
    ///
    /// Other domains and limits follow [`Self::nth_root`]. The
    /// digit budget includes the power of ten used for an irrational
    /// reciprocal. Perfect powers use ordinary division by the exact root.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(3)?;
    /// assert_eq!(cx.recip_nth_root(&Decimal::from(16), 4), Decimal::new(5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn recip_nth_root(&mut self, x: &impl DecimalOperand, n: u32) -> Decimal {
        self.root_power(&x.as_decimal(), 1, n, true)
    }

    /// Correctly round `x` raised to an exact rational exponent.
    /// Reduce the fraction before checking parity. Negative nonzero bases
    /// require an odd reduced denominator. A negative base, including
    /// signed zero, gives a negative result for an odd reduced numerator.
    ///
    /// Zero denominators and zero to the zeroth power are invalid.
    /// Negative exponents follow [`Self::recip_nth_root`] at zero and
    /// infinity. Other rounding rules and limits follow [`Self::nth_root`].
    /// The reduced numerator magnitude times the coefficient digit count
    /// plus exponent alignment must fit the digit budget. Powers of ten
    /// can bypass that product bound.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(4)?;
    /// assert_eq!(cx.pow_ratio(&Decimal::from(-8), 4, 6), Decimal::from(4));
    /// assert_eq!(cx.pow_ratio(&Decimal::from(-8), -1, 3), Decimal::new(-5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn pow_ratio(
        &mut self,
        x: &impl DecimalOperand,
        numerator: i32,
        denominator: u32,
    ) -> Decimal {
        self.root_power(
            &x.as_decimal(),
            numerator.unsigned_abs(),
            denominator,
            numerator < 0,
        )
    }

    /// Raise the magnitude to the reduced numerator before rooting.
    /// The intermediate power need not fit a destination Decimal.
    fn root_power(&mut self, x: &Decimal, power: u32, n: u32, reciprocal: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if n == 0 || (power == 0 && x.is_zero()) {
            return self.invalid();
        }
        if power == 0 {
            return self.round(&Decimal::ONE);
        }
        let gcd = power.gcd(&n);
        let (power, n) = (power / gcd, n / gcd);
        if x.neg && !x.is_zero() && n.is_multiple_of(2) {
            return self.invalid();
        }
        let neg = x.neg && !power.is_multiple_of(2);
        let exponent = i128::from(x.exp) * i128::from(power);
        let preferred = exponent.div_euclid(i128::from(n));
        if x.is_zero() || x.is_infinite() {
            return if reciprocal {
                self.div(&Decimal::ONE, &x.clone().with_sign(neg))
            } else if x.is_zero() {
                self.finish(Decimal::raw(neg, Small(0), bounded(preferred)), false)
            } else {
                Decimal::INFINITY.with_sign(neg)
            };
        }
        if n as usize > self.budget(DEFAULT_DEGREE)
            || (!self.exact && self.p > self.math_places())
            || x.precision() > self.math_places()
        {
            return self.limit();
        }
        let pad = exponent.rem_euclid(i128::from(n)) as usize;
        if power as usize <= self.math_places().saturating_sub(pad) / x.precision() {
            let m = x.coeff.pow(power as usize).scale(pad);
            return self.integer_root(neg, m, bounded(preferred), n, reciprocal);
        }
        if power == 1 || !x.abs().is_power_of_ten() {
            return self.limit();
        }

        // Move all trailing zeros into the exponent before raising to
        // a large power. Restore preferred zeros for exact positive powers.
        let exponent = i128::from(x.adjusted()) * i128::from(power);
        let e = exponent.div_euclid(i128::from(n));
        let pad = exponent.rem_euclid(i128::from(n)) as usize;
        if pad == 0 && !reciprocal {
            let zeros = e - preferred;
            if self.exact && zeros >= self.math_places() as i128 {
                return self.limit();
            }
            // One extra zero suffices to signal a precision cut.
            let keep = zeros.min(self.p as i128) as usize;
            let z = Decimal::raw(neg, Small(1).scale(keep), bounded(e) - keep as i64);
            return self.finish(z, false);
        }
        self.integer_root(neg, Small(1).scale(pad), bounded(e), n, reciprocal)
    }

    /// Split the powered magnitude as M * 10^(n*e) with integral M.
    /// A rational nth root of M must be integral.
    fn integer_root(
        &mut self,
        neg: bool,
        radicand: Coeff,
        e: i64,
        n: u32,
        reciprocal: bool,
    ) -> Decimal {
        let digits = radicand.digits();
        let m = radicand.big();
        let root = m.nth_root(n);
        if root.pow(n) == m {
            let exact = Decimal::raw(neg, root.into(), e);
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
            let k = shift.saturating_mul(n as usize);
            if k >= self.math_places() {
                return self.limit();
            }
            let ratio = ten(k) / m;
            (ratio.nth_root(n), -e - shift as i64)
        } else if width > self.p {
            (root, e)
        } else {
            let shift = self.p + 1 - width;
            let k = shift.saturating_mul(n as usize);
            if digits.saturating_add(k) > self.math_places() {
                return self.limit();
            }
            let scaled = m * ten(k);
            (scaled.nth_root(n), e - shift as i64)
        };
        self.finish(Decimal::raw(neg, q.into(), exp), true)
    }
}

/// Clamp only after division by the degree. At twice the global limit,
/// even every working digit together cannot bring the value into range.
fn bounded(e: i128) -> i64 {
    const BOUND: i128 = 2 * MAX_EXPONENT as i128;
    e.clamp(-BOUND, BOUND) as i64
}
