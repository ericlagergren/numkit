//! Regularized lower and upper incomplete gamma functions.
//! See docs/math/incomplete-gamma.md for the series, tails and work limits.

use super::{Work, reflected};
use crate::{BigInt, Context, Decimal, Operand, Status};

mod distribution;
pub(crate) mod integer;
mod inverse;
mod poisson;

/// Which probability was evaluated directly.
#[derive(Clone, Copy, PartialEq)]
enum Tail {
    /// P(a,x), the lower tail.
    Lower,
    /// Q(a,x), the upper tail.
    Upper,
}

impl Work {
    /// e^log × factor, keeping the exponent outside the product.
    fn gamma_scale(&self, log: &BigInt, factor: &BigInt) -> Decimal {
        let u = self.exp(log);
        let mut value = Decimal::from(self.mul(&BigInt::from(u.coefficient()), factor));
        value.exp = u.exp;
        value
    }

    /// Sum x^k / ((a+1)...(a+k)) for x < a+1. After k ≥ 2 the
    /// remaining geometric majorant costs at most seven digits.
    fn gamma_series(&self, a: &BigInt, x: &BigInt, n: usize) -> Option<BigInt> {
        let unit = self.one();
        let mut term = unit.clone();
        let mut sum = term.clone();
        for k in 1..=usize::MAX {
            term = self.div(&self.mul(&term, x), &(a + &unit * k));
            sum += &term;
            if k >= 2 && self.below(&term, n + 8) {
                return Some(sum);
            }
        }
        None
    }

    /// In the corner a < 1 and x ≤ 1, integrate the exponential series
    /// term by term. P = u (1 − a D), u = x^a / Γ(a+1), and
    /// D = Σ (-1)^(k+1) x^k / (k! (k+a)), k ≥ 1.
    fn gamma_corner(
        &self,
        a: &BigInt,
        x: &BigInt,
        log: &BigInt,
        n: usize,
    ) -> Option<(Decimal, Tail)> {
        let unit = self.one();
        let mut term = unit.clone();
        let mut sum = BigInt::ZERO;
        for k in 1..=usize::MAX {
            term = self.mul(&term, x) / k;
            let add = self.div(&term, &(a + &unit * k));
            if k % 2 == 1 {
                sum += &add;
            } else {
                sum -= &add;
            }
            if self.below(&add, n + 8) {
                let correction = self.mul(a, &sum);
                if log < &-&unit {
                    return Some((self.gamma_scale(log, &(unit - correction)), Tail::Lower));
                }
                // Keep 1−u and u a D separate. The extra places in the
                // workspace cover the leading zeros of a very small a.
                let u = self.fixed(&self.exp(log));
                let q = unit - &u + self.mul(&u, &correction);
                return Some((self.decimal(&q), Tail::Upper));
            }
        }
        None
    }

    /// Reciprocal of b0 + a1/(b1 + a2/(...)), with b0 = x + 1 − a,
    /// bk = b0 + 2k and ak = k(a−k). The ratios c,d of successive
    /// numerators and denominators keep the convergents in scale.
    fn gamma_fraction(&self, a: &BigInt, x: &BigInt, n: usize) -> Option<BigInt> {
        let unit = self.one();
        let mut b = x + &unit - a;
        let mut c = b.clone();
        let mut h = self.div(&unit, &b);
        let mut d = None;
        let mut stable = 0;
        for k in 1..=usize::MAX {
            let weight = (a - &unit * k) * k;
            if weight == BigInt::ZERO {
                return Some(h);
            }
            b += &unit * 2;
            c = &b + self.div(&weight, &c);
            let next = match d {
                None => b.clone(),
                Some(last) => &b + self.div(&weight, &last),
            };
            if c <= BigInt::ZERO || next <= BigInt::ZERO {
                return None;
            }
            h = self.div(&self.mul(&h, &next), &c);
            if self.below(&(&c - &next), n + 8) {
                stable += 1;
                if stable == 3 {
                    return Some(h);
                }
            } else {
                stable = 0;
            }
            d = Some(next);
        }
        None
    }

    /// Cache ln Γ(a+1) when evaluating several arguments at one shape.
    fn gamma_normalizer(&self, a: &Decimal, shape: &BigInt) -> BigInt {
        if *a == Decimal::ONE {
            BigInt::ZERO
        } else {
            self.log_gamma_one_plus(shape.clone(), &self.pi(), &self.ln10())
        }
    }

    /// Evaluate from a ln x − ln Γ(a+1), so inversion can reuse the
    /// shape-dependent constant and work in the logarithmic coordinate.
    fn gamma_tail_at(
        &self,
        shape: &BigInt,
        x: &Decimal,
        mut log: BigInt,
        n: usize,
    ) -> Option<(Decimal, Tail)> {
        let arg = self.fixed(x);
        let one = self.one();
        if *shape < one && *x <= Decimal::ONE {
            return self.gamma_corner(shape, &arg, &log, n);
        }
        log -= &arg;
        // In the proposal only, the fraction converges very slowly just
        // above 1. Spend some spare digits on the lower series instead.
        // The separate forward check still determines acceptance.
        if (*shape >= one && arg < shape + &one)
            || (shape * 1000u32 >= one && arg < &one * ((self.places - n) / 4))
        {
            let sum = self.gamma_series(shape, &arg, n)?;
            Some((self.gamma_scale(&log, &sum), Tail::Lower))
        } else {
            let h = self.gamma_fraction(shape, &arg, n)?;
            Some((self.gamma_scale(&log, &self.mul(shape, &h)), Tail::Upper))
        }
    }
}

impl Context {
    /// Regularized lower incomplete gamma P(a,x), the integral of
    /// t^(a−1) exp(−t) from zero to x divided by Γ(a).
    ///
    /// Requires finite a > 0 and x ≥ 0, including +∞. Uses directed
    /// bounds in the context's rounding mode. At a = 1, round −expm1(−x)
    /// with certified bounds. See [`Self::gamma_q`] for working limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let one = Decimal::ONE;
    /// assert_eq!(cx.gamma_p(&one, &one).to_string(), "0.63212056");
    /// assert_eq!(cx.gamma_q(&one, &one).to_string(), "0.36787944");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn gamma_p(&mut self, a: &impl Operand, x: &impl Operand) -> Decimal {
        self.regularized_gamma(&a.as_decimal(), &x.as_decimal(), Tail::Lower)
    }

    /// Regularized upper incomplete gamma Q(a,x), the integral from x to
    /// infinity divided by Γ(a). The domain is finite a > 0 and x ≥ 0,
    /// including +∞. Both endpoints are exact.
    ///
    /// At a = 1, round exp(−x) using [`Self::exp_certified`]. Integer
    /// shapes through 64 use a finite sum or a positive series. Other shapes
    /// use a positive series or an enclosed continued fraction.
    /// After endpoint handling, an exact context or exhausted working
    /// precision or storage signals [`Status::INSUFFICIENT_STORAGE`].
    pub fn gamma_q(&mut self, a: &impl Operand, x: &impl Operand) -> Decimal {
        self.regularized_gamma(&a.as_decimal(), &x.as_decimal(), Tail::Upper)
    }

    /// At a small integer shape k the first term is x^k/k!. The
    /// true P lies strictly below it with relative error less than x.
    /// Use the side only if the coefficient is short and exact, or
    /// for k=1 if x² is smaller than the input quantum.
    fn gamma_leading_term(&self, a: &Decimal, x: &Decimal) -> Option<Decimal> {
        let k = u32::try_from(a).ok()?;
        if k == 1 && 2 * (x.adjusted() + 1) <= x.exp {
            return Some(x.clone());
        }
        if k > 64 {
            return None;
        }
        let p = self.p.checked_add(4)?;
        let mut guard = Self::new(p).ok()?;
        if !crate::coeff::fits(p as u64) {
            return None;
        }
        let mut term = Decimal::ONE;
        for i in 1..=k {
            term = guard.mul(&term, x);
            term = guard.div(&term, &Decimal::from(i));
            if !term.is_finite() || term.is_zero() || guard.status().contains(Status::INEXACT) {
                return None;
            }
        }
        Some(term)
    }

    /// Round the negation once, reflecting all sign-sensitive modes.
    fn reflected_result(&mut self, f: impl FnOnce(&mut Self) -> Decimal) -> Decimal {
        let mut c = self.with_rounding(reflected(self.rounding));
        c.clear_status();
        let y = f(&mut c);
        self.raise(c.status());
        if y.is_nan() { y } else { -y }
    }

    /// Select a direct tail before rounding either answer.
    fn regularized_gamma(&mut self, a: &Decimal, x: &Decimal, want: Tail) -> Decimal {
        if let Some(q) = self.nan(&[a, x]) {
            return q;
        }
        if !a.is_finite() || a.neg || a.is_zero() || (x.neg && !x.is_zero()) {
            return self.invalid();
        }
        if x.is_zero() || x.is_infinite() {
            return if x.is_zero() == (want == Tail::Lower) {
                self.round(&Decimal::ZERO)
            } else {
                self.round(&Decimal::ONE)
            };
        }
        if *a == Decimal::ONE {
            let neg_x = -x;
            return if want == Tail::Lower {
                self.reflected_result(|c| c.exp_m1_certified(&neg_x))
            } else {
                self.exp_certified(&neg_x)
            };
        }
        if let Ok(n @ 2..=64) = u32::try_from(a) {
            return self.integer_gamma(n, x, want);
        }
        if !self.refinable() {
            return self.limit();
        }
        if want == Tail::Upper && x.adjusted() < -(self.p as i64 + 8) && *a > Decimal::ONE {
            // P ≤ x^a/Γ(a+1) ≤ x, strictly positive even after underflow.
            return self.near(&Decimal::ONE, true);
        }
        if x.adjusted() >= 19 && a.adjusted() < x.adjusted() - 1 {
            // Markov's inequality gives Q ≤ 2^a exp(−x/2).
            return if want == Tail::Upper {
                self.extreme(false, false)
            } else {
                self.near(&Decimal::ONE, true)
            };
        }
        self.refine_positive(true, |c| {
            super::probability::gamma(c, x, a, want == Tail::Upper)
        })
    }
}
