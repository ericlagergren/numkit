//! Regularized lower and upper incomplete gamma functions.
//! See docs/math/incomplete-gamma.md for the series, tails and work limits.

use super::{Work, reflected};
use crate::{BigInt, Context, Decimal, Operand, Status};

mod distribution;
mod inverse;
mod poisson;

/// Stop a slow series or continued fraction explicitly.
const STEP_LIMIT: usize = 65_536;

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
        for k in 1..=STEP_LIMIT {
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
        for k in 1..=STEP_LIMIT {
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
        for k in 1..=STEP_LIMIT {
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

    /// Evaluate at n significant digits plus the scale and reduction guards.
    fn gamma_tail(&self, a: &Decimal, x: &Decimal, n: usize) -> Option<(Decimal, Tail)> {
        let shape = self.fixed(a);
        let log = self.mul(&shape, &self.ln(x)) - self.gamma_normalizer(a, &shape);
        self.gamma_tail_at(&shape, x, log, n)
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
        if *shape >= one && arg < shape + one {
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
    /// Requires finite a > 0 and x ≥ 0, including +∞. At a = 1, round
    /// −expm1(−x) with certified bounds. Other shapes use guard digits.
    /// See [`Self::gamma_q`] for work limits.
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
    /// At a = 1, round exp(−x) with certified bounds. Both tails at this
    /// shape respect [`Self::with_work_limit`]. Other shapes use guarded
    /// approximations. Exact contexts, more than 512 requested digits,
    /// shapes above one million, failure to converge in 65,536 steps or
    /// unresolved rounding signal
    /// [`Status::INSUFFICIENT_STORAGE`] after endpoint handling.
    pub fn gamma_q(&mut self, a: &impl Operand, x: &impl Operand) -> Decimal {
        self.regularized_gamma(&a.as_decimal(), &x.as_decimal(), Tail::Upper)
    }

    /// At a small integer shape k the first term is x^k/k!. The
    /// true P lies strictly below it with relative error less than x.
    /// Use the side only if the coefficient is short and exact.
    fn gamma_leading_term(&self, a: &Decimal, x: &Decimal) -> Option<Decimal> {
        let k = u32::try_from(a).ok()?;
        if k > 64 {
            return None;
        }
        let mut guard = Self {
            p: self.p + 4,
            ..Self::DEFAULT
        };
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
        if self.exact || self.p > 512 || *a > Decimal::from(1_000_000) {
            return self.limit();
        }
        if *a == Decimal::ONE {
            if want == Tail::Upper {
                return self.exp_certified(&-x);
            }
            // P(1,x) = −expm1(−x). Reflect the direction before rounding
            // the negative result, then restore its positive sign even
            // on underflow. An exhausted kernel already returns a quiet NaN.
            let mut work = self.with_rounding(reflected(self.rounding));
            work.clear_status();
            let y = work.exp_m1_certified_with_limit(&-x, self.math_places());
            self.raise(work.status());
            return if y.is_nan() { y } else { -y };
        }
        if x.adjusted() < -(self.p as i64 + 8) && *a > Decimal::ONE {
            // P ≤ x^a/Γ(a+1) ≤ x, strictly positive even after underflow.
            if want == Tail::Upper {
                return self.near(&Decimal::ONE, true);
            }
            if let Some(lead) = self.gamma_leading_term(a, x) {
                return self.near(&lead, true);
            }
        }
        if x.adjusted() >= 19 {
            // Markov's inequality gives Q ≤ 2^a exp(−x/2).
            return if want == Tail::Upper {
                self.extreme(false, false)
            } else {
                self.near(&Decimal::ONE, true)
            };
        }
        for n in [self.p + 40, 2 * self.p + 80] {
            // Q(a,x) vanishes linearly at a=0 for fixed positive x.
            // For tiny a, move it up by whole decades, then undo the shift.
            let extra = (-a.adjusted()).clamp(0, n as i64 + 24);
            let shift = (-a.adjusted() - extra).max(0);
            let mut shape = a.clone();
            shape.exp += shift;
            let w = Work::new(n + 48 + extra as usize);
            let Some((mut z, direct)) = w.gamma_tail(&shape, x, n) else {
                break;
            };
            if shift > 0 {
                if direct != Tail::Upper {
                    return self.limit();
                }
                z.exp -= shift;
            }
            if z.neg || z.is_zero() || z >= Decimal::ONE {
                continue;
            }
            if direct != want {
                if z.adjusted() < -(self.p as i64 + 8) {
                    return self.near(&Decimal::ONE, true);
                }
                let mut exact = Self::UNLIMITED;
                z = exact.sub(&Decimal::ONE, &z);
            }
            if !z.is_finite() || z.precision() < self.p + 16 {
                continue;
            }
            let cut = z.precision().saturating_sub(n - 8) as i64;
            if cut > 0 {
                z.coeff = z.coeff.discard(cut, false).0;
                z.exp += cut;
            }
            if self.certain(&z) {
                return self.approximate(z, false);
            }
        }
        self.limit()
    }
}
