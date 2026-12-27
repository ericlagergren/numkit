//! Standard normal probabilities and inverse Gaussian functions.
//! The guarded accuracy contract is in docs/math/normal.md.

use num_traits::{Signed, ToPrimitive};

use super::Work;
use crate::{BigInt, Context, Decimal, DecimalOperand, Small, Status};

/// Limit the series and continued fraction inside each Newton step.
const PRECISION: usize = 1024;
/// The tail starts from an upper bound and the center from a linear estimate.
const ITERATIONS: usize = 32;

/// Evaluate the smaller probability directly, switching to the central
/// distance when subtracting from one could lose the significant digits.
enum Target {
    /// Solve erf(y) = d, for 0 ≤ d ≤ 1/2.
    Center(Decimal),
    /// Solve erfc(y) = t, for 0 ≤ t ≤ 1/2.
    Tail(Decimal),
}

impl Work {
    /// Use twice the requested places for the alternating series and
    /// cancellation in 1 − erf. Larger arguments use the tail fraction.
    const fn normal(p: usize) -> Self {
        Self::new(2 * (p + 48))
    }

    /// Return the integer part of the square for the fraction, if needed.
    fn tail_square(&self, z: &BigInt) -> Option<u64> {
        let square = (z >> self.bits()).to_u64().unwrap_or(u64::MAX);
        (square >= (self.places / 2) as u64).then_some(square)
    }

    /// Newton correction for −ln(erfc(y)) = target. In the tail the
    /// exponential cancels in the derivative, leaving just 2D.
    fn tail_step(&self, y: &BigInt, target: &BigInt, root_pi: &BigInt) -> Option<BigInt> {
        let z = self.mul(y, y);
        if let Some(square) = self.tail_square(&z) {
            let d = self.tail_denominator(y, square);
            let log = self.ln(&self.decimal(&self.mul(root_pi, &d)));
            return Some(self.div(&(z + log - target), &(d << 1usize)));
        }
        let c = self.one() - self.mul(y, &self.erf_factor(&z));
        if c <= BigInt::ZERO {
            return None;
        }
        let residual = -self.ln(&self.decimal(&c)) - target;
        let exp = self.fixed(&self.exp(&-z));
        if exp == BigInt::ZERO {
            return None;
        }
        Some(self.mul(
            &residual,
            &self.div(&self.mul(root_pi, &c), &(exp << 1usize)),
        ))
    }

    /// Invert on the positive half-line. The tail seed follows from
    /// erfc(y) ≤ exp(−y²). For the center, y ≈ √π d / 2.
    fn invert(&self, target: &Target, p: usize) -> Option<BigInt> {
        let root_pi = self.sqrt(&self.pi());
        let (value, mut y, lost) = match target {
            Target::Center(d) => {
                let value = self.fixed(d);
                let y = self.mul(&value, &root_pi) >> 1usize;
                (value, y, (-d.adjusted()) as usize)
            }
            Target::Tail(t) => {
                let value = -self.ln(t);
                let y = self.sqrt(&value);
                (value, y, 0)
            }
        };
        for _ in 0..ITERATIONS {
            let step = match target {
                Target::Tail(_) => self.tail_step(&y, &value, &root_pi)?,
                Target::Center(_) => {
                    let square = self.mul(&y, &y);
                    let residual = self.mul(&y, &self.erf_factor(&square)) - &value;
                    let exp = self.fixed(&self.exp(&square));
                    self.mul(&residual, &self.mul(&exp, &root_pi)) >> 1usize
                }
            };
            y -= &step;
            if y <= BigInt::ZERO {
                return None;
            }
            if self.below(&step, p + lost + 18) {
                return Some(y);
            }
        }
        None
    }
}

impl Context {
    /// Standard normal cumulative distribution function with guard digits.
    /// Finite nonzero inputs require precision at most 1,024.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// assert_eq!(cx.normal_cdf(&Decimal::ONE).to_string(), "0.84134475");
    /// assert_eq!(cx.normal_inv(&Decimal::new(5, 1)), Decimal::ZERO);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_cdf(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.normal_probability(&x.as_decimal(), false)
    }

    /// Standard normal survival probability P(Z > x), evaluated as Φ(−x).
    /// A positive x uses the small tail directly. As for [`Self::normal_cdf`],
    /// finite nonzero inputs require precision at most 1,024.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let x = Decimal::from(10);
    /// assert_eq!(cx.normal_cdf(&x), Decimal::ONE);
    /// assert_eq!(cx.normal_sf(&x).to_string(), "7.6198530E-24");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_sf(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.normal_probability(&x.as_decimal(), true)
    }

    /// Compute either probability from the same guarded approximation.
    fn normal_probability(&mut self, x: &Decimal, upper: bool) -> Decimal {
        if let Some(q) = self.nan(&[x]) {
            return q;
        }
        // Reflection acts only on numerical values. Preserve NaN signs
        // and diagnostics, and avoid copying a long coefficient.
        let small = x.neg ^ upper;
        if x.is_infinite() {
            return self.finish(if small { Decimal::ZERO } else { Decimal::ONE }, false);
        }
        let half = Decimal::new(5, 1);
        if x.is_zero() {
            return self.round(&half);
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        if x.adjusted() < -(self.p as i64 + 6) {
            return self.near(&half, small);
        }
        if x.adjusted() >= 10 {
            return if small {
                self.extreme(false, false)
            } else {
                self.near(&Decimal::ONE, true)
            };
        }
        let w = Work::normal(self.p);
        let y = w.div(&w.fixed(x).abs(), &w.sqrt(&(w.one() << 1usize)));
        let z = w.mul(&y, &y);
        if !small && z > w.one() * (3 * (self.p + 8)) {
            return self.near(&Decimal::ONE, true);
        }
        if let Some(square) = w.tail_square(&z) {
            let c = w.positive_tail(&y, &z, square);
            // Divide by two exactly without touching the caller's exponent bounds.
            let tail = Decimal::raw(false, c.coeff.mul(&Small(5)), c.exp - 1);
            return if small {
                self.approximate(tail, false)
            } else {
                self.sub(&Decimal::ONE, &tail)
            };
        }
        let e = w.mul(&y, &w.erf_factor(&z));
        let sum = if small { w.one() - e } else { w.one() + e };
        self.approximate(w.decimal(&(sum >> 1usize)), false)
    }

    /// Standard normal density exp(−x²/2) / √(2π) with guard digits.
    /// Both infinities give positive zero. All finite inputs, including
    /// zero, require precision at most 1,024. Exceeding this limit or
    /// using unlimited precision for a finite input returns a quiet NaN
    /// with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// assert_eq!(cx.normal_pdf(&Decimal::ZERO).to_string(), "0.39894228");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_pdf(&mut self, x: &impl DecimalOperand) -> Decimal {
        let x = x.as_decimal();
        if let Some(q) = self.nan(&[&x]) {
            return q;
        }
        if x.is_infinite() {
            return self.round(&Decimal::ZERO);
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        // A zero can have an arbitrarily large positive exponent.
        if !x.is_zero() && x.adjusted() >= 10 {
            return self.extreme(false, false);
        }
        let w = Work::normal(self.p);
        let root = w.sqrt(&(w.pi() << 1usize));
        if x.is_zero() {
            return self.approximate(w.decimal(&w.div(&w.one(), &root)), false);
        }
        let a = w.fixed(&x);
        let z = w.mul(&a, &a) >> 1usize;
        let exp = w.exp(&-z);
        // Divide only the coefficient. The decimal exponent can be far
        // below the smallest fraction in the fixed-point workspace.
        let mut value = Decimal::from(w.div(&BigInt::from(exp.coefficient()), &root));
        value.exp = exp.exp;
        self.approximate(value, false)
    }

    /// Guarded standard normal quantile. At zero or one returns the signed
    /// infinity and signals division by zero. Outside [0, 1] signals invalid
    /// operation. The same work limits apply as for [`Self::erf_inv`].
    pub fn normal_inv(&mut self, p: &impl DecimalOperand) -> Decimal {
        self.inverse_complement(&p.as_decimal(), true)
    }

    /// Guarded inverse complementary error function on [0, 2]. Endpoints
    /// signal division by zero. The work limits match [`Self::erf_inv`].
    pub fn erfc_inv(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.inverse_complement(&x.as_decimal(), false)
    }

    /// Guarded inverse error function on [−1, 1], preserving signed zero.
    /// Endpoints signal division by zero. Outside the domain signals invalid
    /// operation. Nontrivial results require precision at most 1,024.
    /// Exhaustion or failure to converge within 32 steps returns a quiet
    /// NaN and raises [`Status::INSUFFICIENT_STORAGE`].
    pub fn erf_inv(&mut self, x: &impl DecimalOperand) -> Decimal {
        let x = x.as_decimal();
        if let Some(q) = self.nan(&[&x]) {
            return q;
        }
        let a = x.abs();
        if a > Decimal::ONE {
            return self.invalid();
        }
        if x.is_zero() {
            return self.round(&x);
        }
        let target = if a <= Decimal::new(5, 1) {
            Target::Center(a)
        } else {
            Target::Tail({ Self::UNLIMITED }.sub(&Decimal::ONE, &a))
        };
        self.solve_gaussian(target, x.neg, false)
    }

    /// For the quantile use −√2 erfc⁻¹(2p). Reflect around one before
    /// computing the distance to the nearest endpoint or the center.
    fn inverse_complement(&mut self, x: &Decimal, normal: bool) -> Decimal {
        if let Some(q) = self.nan(&[x]) {
            return q;
        }
        let upper = Decimal::from(if normal { 1 } else { 2 });
        if *x < Decimal::ZERO || *x > upper {
            return self.invalid();
        }
        let two = Decimal::from(2);
        let mut exact = Self::UNLIMITED;
        let v = if normal {
            exact.mul(x, &two)
        } else {
            x.clone()
        };
        if !v.is_finite() {
            return self.limit();
        }
        if v == Decimal::ONE {
            return self.round(&Decimal::ZERO);
        }
        let neg = (v > Decimal::ONE) ^ normal;
        let target = if v <= Decimal::new(5, 1) {
            Target::Tail(v)
        } else if v >= Decimal::new(15, 1) {
            Target::Tail(exact.sub(&two, &v))
        } else {
            Target::Center(exact.sub(&v, &Decimal::ONE).abs())
        };
        self.solve_gaussian(target, neg, normal)
    }

    /// Handle singular endpoints and tiny linear responses before Newton.
    fn solve_gaussian(&mut self, target: Target, neg: bool, normal: bool) -> Decimal {
        let x = match &target {
            Target::Center(x) | Target::Tail(x) => x,
        };
        if !x.is_finite() {
            return self.limit();
        }
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(neg);
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let w = Work::normal(self.p);
        let scale = if normal {
            w.sqrt(&(w.one() << 1usize))
        } else {
            w.one()
        };
        let y = if matches!(target, Target::Center(_)) && x.adjusted() < -(self.p as i64 + 48) {
            let factor = w.decimal(&(w.mul(&scale, &w.sqrt(&w.pi())) >> 1usize));
            Decimal::raw(neg, x.coeff.mul(&factor.coeff), x.exp + factor.exp)
        } else {
            let Some(y) = w.invert(&target, self.p) else {
                return self.limit();
            };
            w.decimal(&w.mul(&y, &scale)).with_sign(neg)
        };
        self.approximate(y, false)
    }
}
