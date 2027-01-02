//! Integer certificates for real roots. See docs/math/roots.md.

mod reverse;

use num_integer::Integer;

use super::certified_exp::{Rational, rational_power};
use crate::{
    Coeff, Context, Decimal, MAX_EXPONENT, Operand, Small,
    coeff::{fits, ten},
};

/// Highest degree for an integer root. Its Newton iteration can take many
/// steps at high degrees. Larger ones use logarithms.
const INTEGER_DEGREE: u32 = 1024;
/// Longest scaled radicand for an integer root, in digits.
const INTEGER_DIGITS: u128 = 100_000;

impl Context {
    /// Correctly round the real nth root of `x` in the context's mode.
    /// Exact roots prefer the input exponent divided by `n`, rounded
    /// toward negative infinity. Zeros preserve their sign.
    ///
    /// A zero degree or an even root of a negative nonzero value signals
    /// [`crate::Status::INVALID_OPERATION`]. An exact context also rejects
    /// irrational results. NaNs propagate as usual.
    ///
    /// Exact results are recognized from the factors of the operand. The
    /// others are irrational and refined until their rounding is certain.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.nth_root(&Decimal::from(-32), 5), Decimal::from(-2));
    /// assert_eq!(cx.nth_root(&Decimal::from(2), 4), Decimal::new(1189, 3));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn nth_root(&mut self, x: &impl Operand, n: u32) -> Decimal {
        self.root_power(&x.as_decimal(), 1, n, false)
    }

    /// Correctly round the reciprocal of the real nth root of `x`.
    /// No intermediate root is rounded. Signed zeros give signed infinities
    /// and [`crate::Status::DIVISION_BY_ZERO`]. Valid infinite inputs give
    /// signed zeros as in [`Self::div`]. An exact context rejects a
    /// nonterminating reciprocal.
    ///
    /// Other domains follow [`Self::nth_root`]. Perfect powers use
    /// ordinary division by the exact root.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(3)?;
    /// assert_eq!(cx.recip_nth_root(&Decimal::from(16), 4), Decimal::new(5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn recip_nth_root(&mut self, x: &impl Operand, n: u32) -> Decimal {
        self.root_power(&x.as_decimal(), 1, n, true)
    }

    /// Correctly round `x` raised to an exact rational exponent.
    /// Reduce the fraction before checking parity. Negative nonzero bases
    /// require an odd reduced denominator. A negative base, including
    /// signed zero, gives a negative result for an odd reduced numerator.
    ///
    /// Zero denominators and zero to the zeroth power are invalid.
    /// Negative exponents follow [`Self::recip_nth_root`] at zero and
    /// infinity. Other rounding rules follow [`Self::nth_root`]. An exact
    /// context signals [`crate::Status::INSUFFICIENT_STORAGE`] if the
    /// allocator refuses the space for an exact power.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(4)?;
    /// assert_eq!(cx.pow_ratio(&Decimal::from(-8), 4, 6), Decimal::from(4));
    /// assert_eq!(cx.pow_ratio(&Decimal::from(-8), -1, 3), Decimal::new(-5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn pow_ratio(&mut self, x: &impl Operand, numerator: i32, denominator: u32) -> Decimal {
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
        // These specialized integer kernels only need a guard digit and
        // a sticky remainder, even at very large destination precisions.
        if !reciprocal && power == 1 {
            match n {
                1 => return self.round(x),
                2 => return self.sqrt_round(x, self.rounding),
                3 => return self.cbrt(x),
                _ => (),
            }
        }
        let pad = exponent.rem_euclid(i128::from(n)) as u32;
        let digits = x.precision() as u128 * u128::from(power) + u128::from(pad);
        // An inexact root needs a radicand of about n p digits.
        let scaled = if self.exact {
            digits
        } else {
            digits + (self.p as u128 + 1) * u128::from(n)
        };
        if n <= INTEGER_DEGREE && scaled <= INTEGER_DIGITS {
            let m = x.coeff.pow(power as usize).scale(pad as usize);
            return self.integer_root(neg, m, bounded(preferred), n, reciprocal);
        }

        match rational_power(self.p, x, power.into(), n.into(), reciprocal) {
            Rational::Exact(mut z) => {
                z.neg = neg;
                if !reciprocal {
                    // The preferred exponent is not above that of z. One
                    // extra zero suffices to signal a precision cut.
                    let zeros = u64::try_from(i128::from(z.exp) - preferred).unwrap_or(0);
                    let keep = if self.exact {
                        zeros
                    } else {
                        zeros.min((self.p + 1 - z.precision()) as u64)
                    };
                    if !fits(keep) {
                        return self.limit();
                    }
                    z.coeff = z.coeff.scale(keep as usize);
                    z.exp -= keep as i64;
                }
                return self.finish(z, false);
            }
            Rational::Long if self.exact => return self.limit(),
            Rational::Endless if self.exact => return self.invalid(),
            _ => {}
        }
        self.inexact_root_power(x, power, n, reciprocal, neg)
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
            let k = shift * n as usize;
            let ratio = ten(k) / m;
            (ratio.nth_root(n), -e - shift as i64)
        } else if width > self.p {
            (root, e)
        } else {
            let shift = self.p + 1 - width;
            let k = shift * n as usize;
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
