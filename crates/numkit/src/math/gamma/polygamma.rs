//! Higher logarithmic derivatives on the positive real axis.

use super::factorial;
use crate::{Context, Decimal, Operand, Rounding, Status, discrete};

/// Bound the rising factorials and the number of multiplications per term.
const ORDER: u32 = 32;
/// Maximum requested digits for orders one and higher.
const PRECISION: usize = WORK - 64;
/// Maximum digits in the directed Euler-Maclaurin sum.
const WORK: usize = if Context::MAX_PRECISION < (u32::MAX / 3) as usize {
    Context::MAX_PRECISION
} else {
    (u32::MAX / 3) as usize
};
/// Maximum number of Bernoulli terms in one attempt.
const TERMS: u32 = (u32::MAX - ORDER) / 2;

/// Raise a positive argument to a small integer power. All products
/// preserve the direction of the supplied bound.
fn power(c: &mut Context, x: &Decimal, mut n: u32) -> Decimal {
    let mut z = Decimal::ONE;
    let mut u = x.clone();
    while n != 0 {
        if n % 2 == 1 {
            z = c.mul(&z, &u);
        }
        n >>= 1;
        if n != 0 {
            u = c.mul(&u, &u);
        }
    }
    z
}

/// Opposite rounding directions with the full exponent range.
const fn contexts(p: usize) -> (Context, Context) {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    (
        c.with_rounding(Rounding::Floor),
        c.with_rounding(Rounding::Ceiling),
    )
}

/// Enclose n! times the defining Hurwitz sum at positive x.
fn bounds(n: u32, x: &Decimal, p: usize) -> Option<(Decimal, Decimal)> {
    let (mut down, mut up) = contexts(p);
    let lower = down.round(x);
    let upper = up.round(x);
    let f = Decimal::from(factorial(1, n + 1));
    let mut lo = Decimal::ZERO;
    let mut hi = Decimal::ZERO;
    // Sum positive terms until the shifted argument is at least 3p.
    let target = 3 * p as u32;
    let steps = if *x >= Decimal::from(target) {
        0
    } else {
        target
    };
    for k in 0..steps {
        let k = Decimal::from(k);
        let a = down.add(&lower, &k);
        let b = up.add(&upper, &k);
        let a = power(&mut down, &a, n + 1);
        let b = power(&mut up, &b, n + 1);
        let l = down.div(&f, &b);
        let h = up.div(&f, &a);
        lo = down.add(&lo, &l);
        hi = up.add(&hi, &h);
    }

    // Let u=1/(x+steps). The integral and half-endpoint terms are
    // (n−1)! u^n and n! u^(n+1)/2.
    let shift = Decimal::from(steps);
    let a = down.add(&lower, &shift);
    let b = up.add(&upper, &shift);
    let u = down.div(&Decimal::ONE, &b);
    let v = up.div(&Decimal::ONE, &a);
    let mut a = power(&mut down, &u, n);
    let mut b = power(&mut up, &v, n);
    let first = Decimal::from(factorial(1, n));
    lo = down.fma(&first, &a, &lo);
    hi = up.fma(&first, &b, &hi);
    let mut exact = Context::UNLIMITED;
    let half = exact.div(&f, &Decimal::from(2));
    let l = down.mul(&a, &u);
    let h = up.mul(&b, &v);
    lo = down.fma(&half, &l, &lo);
    hi = up.fma(&half, &h, &hi);

    // The rth term is B_(2r) (n+2r−1)!/(2r)! u^(n+2r).
    // The signed first omitted term bounds the remainder for x>0.
    let square_lo = down.mul(&u, &u);
    let square_hi = up.mul(&v, &v);
    let cutoff = hi.adjusted() - p as i64 + 8;
    for r in 1..=TERMS {
        a = down.mul(&a, &square_lo);
        b = up.mul(&b, &square_hi);
        let scale = Decimal::from(factorial(2 * r + 1, 2 * r + n));
        let bernoulli = discrete::bernoulli_even(2 * r).ok()?;
        let subtract = r % 2 == 0;
        let magnitude = if subtract { -bernoulli } else { bernoulli };
        let h = magnitude.to_decimal(&mut up);
        let h = up.mul(&h, &scale);
        let h = up.mul(&h, &b);
        if h.adjusted() < cutoff {
            if subtract {
                lo = down.sub(&lo, &h);
            } else {
                hi = up.add(&hi, &h);
            }
            return Some((lo, hi));
        }
        let l = magnitude.to_decimal(&mut down);
        let l = down.mul(&l, &scale);
        let l = down.mul(&l, &a);
        if subtract {
            lo = down.sub(&lo, &h);
            hi = up.sub(&hi, &l);
        } else {
            lo = down.add(&lo, &l);
            hi = up.add(&hi, &h);
        }
    }
    None
}

impl Context {
    /// The trigamma function ψ′(x), equal to [`Self::polygamma`] of order 1.
    /// Positive arguments use a directed sum. Either zero gives positive
    /// infinity with [`Status::DIVISION_BY_ZERO`]. Negative inputs signal
    /// [`Status::INVALID_OPERATION`]. At positive infinity the limit is zero.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.trigamma(&Decimal::ONE).to_string(), "1.644934067");
    /// assert_eq!(c.polygamma(2, &Decimal::ONE).to_string(), "-2.404113806");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn trigamma(&mut self, x: &impl Operand) -> Decimal {
        self.polygamma(1, x)
    }

    /// Derivative of order n of the digamma function. Order zero delegates
    /// to [`Self::digamma`] with its full domain and limits.
    ///
    /// Positive orders support x>0. Either signed zero gives the right-hand
    /// limit with [`Status::DIVISION_BY_ZERO`]. Negative arguments signal
    /// [`Status::INVALID_OPERATION`]. Positive infinity maps to signed zero.
    /// The sign is positive for odd n and negative for even n.
    ///
    /// Positive finite arguments allow orders 1 through 32.
    /// Insufficient storage, excessive order and
    /// unresolved rounding give NaN with [`Status::INSUFFICIENT_STORAGE`].
    pub fn polygamma(&mut self, n: u32, x: &impl Operand) -> Decimal {
        if n == 0 {
            return self.digamma(x);
        }
        let x = x.as_decimal();
        if let Some(nan) = self.nan(&[&x]) {
            return nan;
        }
        let neg = n.is_multiple_of(2);
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(neg);
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return self.round(&Decimal::ZERO.with_sign(neg));
        }
        if n > ORDER || self.exact || self.p > PRECISION {
            return self.limit();
        }
        let adjusted = i128::from(x.adjusted());
        let threshold = self.p as i128 + 24;
        // Close to zero use n!/x^(n+1), with relative correction
        // bounded by 2 x^(n+1). Far from zero use (n−1)!/x^n,
        // with relative correction bounded by n/x.
        if (adjusted + 1) * i128::from(n + 1) < -threshold {
            return self.polygamma_leading(n + 1, &x, neg);
        }
        if adjusted > threshold {
            return self.polygamma_leading(n, &x, neg);
        }
        let mut p = self.p + 24;
        loop {
            let Some((a, b)) = bounds(n, &x, p) else {
                return self.limit();
            };
            if let Some(value) = self.polygamma_round(a, b, neg, false) {
                return value;
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }

    /// Evaluate (k−1)!/x^k without overflowing its denominator. For
    /// 1 ≤ k ≤ 33 the normalized leading value lies in (10^-34,10^36).
    fn polygamma_leading(&mut self, k: u32, x: &Decimal, neg: bool) -> Decimal {
        let shift = -i128::from(x.adjusted()) * i128::from(k);
        if shift > i128::from(self.emax) + 40 {
            return self.extreme(neg, true);
        }
        if shift < i128::from(self.etiny()) - 40 {
            return self.extreme(neg, false);
        }
        let (mut down, mut up) = contexts(self.p + 12);
        let m = Self::mantissa(x);
        let l = down.round(&m);
        let h = up.round(&m);
        let l = power(&mut down, &l, k);
        let h = power(&mut up, &h, k);
        let f = Decimal::from(factorial(1, k));
        let mut a = down.div(&f, &h);
        let mut b = up.div(&f, &l);
        a.exp += shift as i64;
        b.exp += shift as i64;
        self.polygamma_round(a, b, neg, true)
            .unwrap_or_else(|| self.limit())
    }

    /// Check for agreement in both result representation and status.
    fn polygamma_round(
        &mut self,
        a: Decimal,
        b: Decimal,
        neg: bool,
        near: bool,
    ) -> Option<Decimal> {
        let round = |v: Decimal| {
            let v = v.with_sign(neg);
            let mut c = *self;
            c.clear_status();
            let z = if near { c.near(&v, neg) } else { c.round(&v) };
            (z, c.status())
        };
        let (lo, flags) = round(a);
        let (hi, other) = round(b);
        if flags.contains(Status::INEXACT) && flags == other && lo.total_cmp(&hi).is_eq() {
            self.raise(flags);
            Some(lo)
        } else {
            None
        }
    }
}
