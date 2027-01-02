//! Complete real elliptic integrals using the arithmetic-geometric mean.
mod third;

use crate::{Context, Decimal, Operand, Rounding, Small, Status};

/// Repeated square roots halve the exponent gap. Once the arguments
/// are comparable the AGM gains roughly twice as many digits per step.
/// This is a scheduling estimate. The enclosure test decides convergence.
const fn steps(digits: usize) -> u32 {
    i64::BITS + digits.ilog2() + 8
}

/// One directed side of a ≥ b > 0 and E/K, scaled to keep a of order one.
struct Side {
    /// Context with a fixed rounding direction.
    c: Context,
    /// Arithmetic iterate.
    a: Decimal,
    /// Geometric iterate.
    b: Decimal,
    /// Initial mean of squares, less the accumulated corrections.
    factor: Decimal,
}

impl Side {
    /// Start from 1 and sqrt(1−m), swapping for m<0. Divide both
    /// lengths by 10^e before squaring or taking a mean.
    fn new(mut c: Context, m: &Decimal, e: i64) -> Self {
        let (a, b, aa, bb) = if m.neg {
            let mut u = m.abs();
            u.exp -= 2 * e;
            let bb = Decimal::raw(false, Small(1), -2 * e);
            let aa = c.add(&bb, &u);
            let a = c.sqrt_round(&aa, c.rounding);
            (a, Decimal::raw(false, Small(1), -e), aa, bb)
        } else {
            // Subtract the original parameter before rounding. A very
            // small positive complement must not disappear here.
            let bb = c.sub(&Decimal::ONE, m);
            let b = c.sqrt_round(&bb, c.rounding);
            (Decimal::ONE, b, Decimal::ONE, bb)
        };
        let sum = c.add(&aa, &bb);
        let factor = c.div(&sum, &Decimal::from(2));
        Self { c, a, b, factor }
    }

    /// Both means are monotone in both inputs.
    fn advance(&mut self) {
        let sum = self.c.add(&self.a, &self.b);
        let product = self.c.mul(&self.a, &self.b);
        self.a = self.c.div(&sum, &Decimal::from(2));
        self.b = self.c.sqrt_round(&product, self.c.rounding);
    }

    /// Bound 2^k ((a−b)/2)^2. Clamp a negative lower gap to zero.
    fn correction(&mut self, gap: &Decimal, k: u32) -> Decimal {
        if gap.neg {
            return Decimal::ZERO;
        }
        let v = self.c.div(gap, &Decimal::from(2));
        let square = self.c.mul(&v, &v);
        self.c
            .mul(&square, &Decimal::from(crate::BigUint::from(1u8) << k))
    }

    /// The common limit lies between the current geometric and arithmetic
    /// means. Divide by the opposite bound to enclose the reciprocal.
    fn result(&mut self, denominator: &Decimal, e: i64, second: bool) -> Decimal {
        let half_pi = self.c.frac_pi_2();
        let mut z = self.c.div(&half_pi, denominator);
        if second {
            z = self.c.mul(&z, &self.factor);
            z.exp += e;
        } else {
            z.exp -= e;
        }
        z
    }
}

/// Enclose K or E from fresh directed iterates at precision p.
fn bounds(m: &Decimal, second: bool, p: usize) -> Option<(Decimal, Decimal)> {
    let e = if m.neg { m.adjusted().max(0) / 2 } else { 0 };
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    let mut lo = Side::new(c.with_rounding(Rounding::Floor), m, e);
    let mut hi = Side::new(c.with_rounding(Rounding::Ceiling), m, e);
    for k in 0..steps(p) {
        let upper_gap = hi.c.sub(&hi.a, &lo.b);
        if upper_gap.is_zero() || upper_gap.adjusted() < hi.a.adjusted() - p as i64 + 8 {
            if second {
                // The next gap is at most half the current gap. Thus
                // the doubled-weight corrections decrease by at least
                // a factor of two and the whole tail is at most twice
                // its first term.
                let tail = hi.correction(&upper_gap, k + 1);
                lo.factor = lo.c.sub(&lo.factor, &tail);
                if lo.factor <= Decimal::ZERO {
                    return None;
                }
            }
            let a = lo.result(&hi.a, e, second);
            let b = hi.result(&lo.b, e, second);
            return (a.is_finite() && b.is_finite()).then_some((a, b));
        }
        if second {
            let lower_gap = lo.c.sub(&lo.a, &hi.b);
            let lower = lo.correction(&lower_gap, k);
            let upper = hi.correction(&upper_gap, k);
            lo.factor = lo.c.sub(&lo.factor, &upper);
            hi.factor = hi.c.sub(&hi.factor, &lower);
        }
        lo.advance();
        hi.advance();
    }
    None
}

impl Context {
    /// Complete elliptic integral of the first kind K(m), using parameter
    /// m (the squared modulus). Integrates 1 / √(1 − m sin² θ) over
    /// 0 ≤ θ ≤ π/2. At m = 1, returns positive infinity and raises
    /// [`Status::DIVISION_BY_ZERO`]. At negative infinity the limit is zero.
    ///
    /// An argument above 1 signals [`Status::INVALID_OPERATION`].
    /// Exhausting representable or available workspace gives quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let m = Decimal::new(5, 1);
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.elliptic_k(&m).to_string(), "1.854074677");
    /// assert_eq!(cx.elliptic_e(&m).to_string(), "1.350643881");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn elliptic_k(&mut self, m: &impl Operand) -> Decimal {
        self.elliptic(&m.as_decimal(), false)
    }

    /// Complete elliptic integral of the second kind E(m), using parameter
    /// m (the squared modulus). Integrates √(1 − m sin² θ) over
    /// 0 ≤ θ ≤ π/2. The value at m = 1 is exactly 1. At negative infinity
    /// the limit is positive infinity. The domain and work limits are the
    /// same as for [`Self::elliptic_k`].
    pub fn elliptic_e(&mut self, m: &impl Operand) -> Decimal {
        self.elliptic(&m.as_decimal(), true)
    }

    /// Handle singularities, then refine until both destination
    /// representations and their flags agree.
    fn elliptic(&mut self, m: &Decimal, second: bool) -> Decimal {
        if let Some(n) = self.nan(&[m]) {
            return n;
        }
        if m > &Decimal::ONE {
            return self.invalid();
        }
        if m == &Decimal::ONE {
            if second {
                return self.round(&Decimal::ONE);
            }
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if m.is_infinite() {
            return if second {
                Decimal::INFINITY
            } else {
                self.round(&Decimal::ZERO)
            };
        }
        let Some(mut p) = self.places(16) else {
            return self.limit();
        };
        if m.is_zero() {
            return self.frac_pi_2();
        }
        let mut c = Self {
            p: self.p + 12,
            ..Self::DEFAULT
        };
        if second && !m.neg {
            // 0 < E(m)−1 ≤ sqrt(1−m) by the triangle inequality.
            let y = c.sub(&Decimal::ONE, m);
            if y.adjusted() < -2 * (self.p as i64 + 8) {
                return self.near(&Decimal::ONE, false);
            }
        }
        // 0 < E(−u)−sqrt(u) ≤ π/2. If this is below the last place
        // of both directed roots, only its positive sign is needed.

        loop {
            let large = second && m.neg && m.adjusted() > 2 * (c.p as i64 + 8);
            let (a, b) = if large {
                let u = m.abs();
                (
                    c.sqrt_round(&u, Rounding::Floor),
                    c.sqrt_round(&u, Rounding::Ceiling),
                )
            } else if let Some(pair) = bounds(m, second, p) {
                pair
            } else {
                return self.limit();
            };
            let round = |v: &Decimal| {
                let mut out = *self;
                out.clear_status();
                let z = if large {
                    out.near(v, false)
                } else {
                    out.round(v)
                };
                (z, out.status())
            };
            let (left, flags) = round(&a);
            let (right, other) = round(&b);
            if flags.contains(Status::INEXACT) && flags == other && left.total_cmp(&right).is_eq() {
                self.raise(flags);
                return left;
            }
            let Some(next) = crate::math::finer(p) else {
                return self.limit();
            };
            p = next;
            c.p = p;
        }
    }
}
