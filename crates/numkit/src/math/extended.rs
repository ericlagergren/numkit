//! Extra decimal functions. Compound expressions use an independent
//! context so intermediate flags and exponent limits stay local.

use super::{certified_log::rational, finer};
use crate::{
    Context, Decimal, Operand, Rounding, Small, Status,
    coeff::fits,
    elementary::{
        Trig,
        approx::{Arg, Exp, Inverse, Log, Op},
    },
};

mod stable;

impl Context {
    /// Square root with explicit directed rounding. The ordinary
    /// GDA square root always uses nearest-even.
    pub fn sqrt_round(&mut self, x: &impl Operand, mode: Rounding) -> Decimal {
        self.sqrt_with(&x.as_decimal(), mode)
    }

    /// Real cube root. An integer guard digit plus the remainder of
    /// the cube distinguish exact ties from values just above them.
    pub fn cbrt(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(z) = self.nan(&[&x]) {
            return z;
        }
        if x.is_infinite() {
            return x.into_owned();
        }
        let e = x.exp.div_euclid(3);
        if x.is_zero() {
            return self.finish(Decimal::raw(x.neg, Small(0), e), false);
        }
        let mut m = x.coeff.scale(x.exp.rem_euclid(3) as usize);
        let mut e = e;
        let mut tail = false;
        // As for a square root, a boundary has a cube of at most 3p+3 digits.
        if !self.exact
            && let Some((head, cut, lost)) = m.leading(3 * self.p + 8, 3)
        {
            (m, tail) = (head, lost);
            e += (cut / 3) as i64;
        }
        let shift = if self.exact {
            0
        } else {
            (self.p + 1).saturating_sub(m.digits().div_ceil(3))
        };
        // A perfect cube already has the preferred exponent. Test before
        // appending three zeroes per extra root digit. Never certify a truncated radicand as exact.
        if shift != 0 && !tail {
            if let Small(v) = m {
                let root = num_integer::Roots::cbrt(&v);
                if root.pow(3) == v {
                    return self.finish(Decimal::raw(x.neg, Small(root), e), false);
                }
            } else if shift >= m.digits().div_ceil(3) {
                // Only pay for an extra large root when padding would
                // at least double the size of the radicand.
                let n = m.big();
                let root = n.cbrt();
                if root.pow(3) == n {
                    return self.finish(Decimal::raw(x.neg, root.into(), e), false);
                }
            }
        }
        if !fits(3 * shift as u64) {
            return self.limit();
        }
        m = m.scale(shift * 3);
        let n = m.big();
        let q = n.cbrt();
        let sticky = tail || q.pow(3) != n;
        if self.exact && sticky {
            return self.invalid();
        }
        let mut z = Decimal::raw(x.neg, q.into(), e - shift as i64);
        if !sticky {
            z.exp += z.coeff.strip(shift) as i64;
        }
        self.finish(z, sticky)
    }

    /// Exponentiation with an exact signed integer exponent.
    pub fn powi(&mut self, x: &impl Operand, n: i32) -> Decimal {
        self.pow(x, &Decimal::from(n))
    }

    /// Two raised to a decimal exponent.
    pub fn exp2(&mut self, x: &impl Operand) -> Decimal {
        self.pow(&Decimal::from(2), x)
    }

    /// Try a word kernel first. Otherwise evaluate in a wider context with
    /// `extra` digits for cancellation, and double its precision until the
    /// rounding is certain. The result of `f` has an error of a few units,
    /// times 10^lost. The exact value must not be a rounding boundary.
    /// Never leak internal conditions to the caller.
    pub(super) fn guarded(
        &mut self,
        op: Option<Op>,
        extra: usize,
        lost: usize,
        f: impl Fn(&mut Self) -> Decimal,
    ) -> Decimal {
        if let Some(z) = self.quick(op, false) {
            return z;
        }
        let Some(mut p) = self.places(extra) else {
            return self.limit();
        };
        loop {
            let mut work = Self { p, ..Self::DEFAULT };
            let z = f(&mut work);
            if work.flags.contains(Status::INSUFFICIENT_STORAGE) {
                return self.limit();
            }
            if z.is_nan() {
                return self.invalid();
            }
            if z.is_infinite() {
                return self.overflow(z.neg);
            }
            if self.resolved(&z, lost, false) {
                return self.approximate(z, false);
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }

    /// Exponent n of an operand that equals 2^n. Without an odd factor,
    /// the coefficient of a negative power is exactly a power of five.
    fn power_of_two(x: &Decimal) -> Option<i64> {
        let e = x.exp.unsigned_abs();
        // Bound the work by the input length.
        if x.exp > 0 || e > 2 * x.precision() as u64 {
            return None;
        }
        let m = x.coefficient();
        let bits = m.trailing_zeros().unwrap_or(0);
        let odd = num_traits::Pow::pow(crate::BigUint::from(5u8), e);
        (m >> bits == odd).then(|| bits as i64 + x.exp)
    }

    /// Logarithm to base two.
    pub fn log2(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if !x.is_finite() || x.neg || x.is_zero() {
            return self.ln(x.as_ref());
        }
        if *x == Decimal::ONE {
            return Decimal::ZERO;
        }
        if let Some(n) = Self::power_of_two(&x) {
            return self.round(&Decimal::from(n));
        }
        let op = Arg::new(&x).map(|x| Op::Log(Log::Binary, x));
        if let Some(z) = self.quick(op, false) {
            return z;
        }
        self.refined(Self::near_one(&x), false, |w| {
            (w.decimal(&w.div(&w.ln(&x), &w.ln2())), 0)
        })
    }

    /// The leading correction is smaller than |x|^order here. A signed
    /// tail is safe only below the input quantum, even when the input
    /// has many more digits than the destination.
    const fn negligible(&self, x: &Decimal, order: i64) -> bool {
        let adj = x.adjusted();
        adj < -(self.p as i64 + 8) && order * (adj + 1) <= x.exp
    }

    /// Leading zeros of a small operand. A subtraction of values near one
    /// loses as many digits. A tiny operand reaches the evaluation only with
    /// a coefficient of comparable length.
    fn zeros(x: &Decimal) -> usize {
        (-x.adjusted()).max(0) as usize
    }

    /// Natural exponential minus one, preserving signed zero.
    pub fn exp_m1(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(z) = self.nan(&[&x]) {
            return z;
        }
        if x.is_infinite() {
            return if x.neg {
                -Decimal::ONE
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_zero() {
            return self.round(&x);
        }
        if self.negligible(&x, 2) {
            return self.near(&x, false);
        }
        if x.neg && x.abs() > Decimal::from((self.p + 8) * 3) {
            return self.near(&-Decimal::ONE, false);
        }
        let op = Arg::new(&x).map(|x| Op::Exp(Exp::MinusOne, x));
        self.guarded(op, 2 * Self::zeros(&x), 0, |w| {
            let a = w.exp(x.as_ref());
            w.sub(&a, &Decimal::ONE)
        })
    }

    /// Natural logarithm of one plus x, including tiny arguments.
    pub fn ln_1p(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if !x.is_finite() {
            return self.ln(x.as_ref());
        }
        if x.is_zero() {
            return self.round(&x);
        }
        if *x == -Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return -Decimal::INFINITY;
        }
        if *x < -Decimal::ONE {
            return self.invalid();
        }
        if self.negligible(&x, 2) {
            return self.near(&x, true);
        }
        let op = Arg::new(&x).map(|x| Op::Log(Log::PlusOne, x));
        let zeros = Self::zeros(&x);
        self.guarded(op, 2 * zeros, zeros, |w| {
            let a = w.add(&Decimal::ONE, x.as_ref());
            w.ln(&a)
        })
    }

    /// Hyperbolic sine.
    pub fn sinh(&mut self, x: &impl Operand) -> Decimal {
        self.hyperbolic(&x.as_decimal(), false)
    }

    /// Hyperbolic cosine.
    pub fn cosh(&mut self, x: &impl Operand) -> Decimal {
        self.hyperbolic(&x.as_decimal(), true)
    }

    /// Compute (exp(x) ± exp(-x))/2 with guard digits before rounding.
    fn hyperbolic(&mut self, x: &Decimal, cosine: bool) -> Decimal {
        if let Some(z) = self.nan(&[x]) {
            return z;
        }
        if x.is_infinite() {
            return Decimal::INFINITY.with_sign(!cosine && x.neg);
        }
        if x.is_zero() {
            return if cosine { Decimal::ONE } else { self.round(x) };
        }
        if (cosine && x.adjusted() < -(self.p as i64 + 8)) || self.negligible(x, 3) {
            return if cosine {
                self.near(&Decimal::ONE, false)
            } else {
                self.near(x, x.neg)
            };
        }
        let op = if cosine { Exp::Cosh } else { Exp::Sinh };
        let op = Arg::new(x).map(|x| Op::Exp(op, x));
        self.guarded(op, 3 * Self::zeros(x), 0, |w| {
            let p = w.exp(x);
            let q = w.exp(&-x);
            let a = if cosine { w.add(&p, &q) } else { w.sub(&p, &q) };
            w.div(&a, &Decimal::from(2))
        })
    }

    /// Hyperbolic tangent. Evaluate with a nonpositive exponential
    /// argument to avoid dividing two overflowing exponentials.
    pub fn tanh(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(z) = self.nan(&[&x]) {
            return z;
        }
        if x.is_infinite() {
            return Decimal::ONE.with_sign(x.neg);
        }
        if x.is_zero() {
            return self.round(&x);
        }
        if self.negligible(&x, 3) {
            return self.near(&x, !x.neg);
        }
        if x.abs() > Decimal::from((self.p + 8) * 2) {
            return self.near(&Decimal::ONE.with_sign(x.neg), !x.neg);
        }
        let op = Arg::new(&x).map(|x| Op::Exp(Exp::Tanh, x));
        let zeros = Self::zeros(&x);
        self.guarded(op, 3 * zeros, zeros, |w| {
            let a = w.mul(&x.abs(), &Decimal::from(-2));
            let b = w.exp(&a);
            let p = w.sub(&Decimal::ONE, &b);
            let q = w.add(&Decimal::ONE, &b);
            w.div(&p, &q).with_sign(x.neg)
        })
    }

    /// Inverse hyperbolic sine.
    /// See [`Self::asinh_certified`] for a directed rounding check.
    pub fn asinh(&mut self, x: &impl Operand) -> Decimal {
        self.inverse_hyperbolic(&x.as_decimal(), false)
    }

    /// Inverse hyperbolic cosine, defined for x >= 1.
    /// See [`Self::acosh_certified`] for a directed rounding check.
    pub fn acosh(&mut self, x: &impl Operand) -> Decimal {
        self.inverse_hyperbolic(&x.as_decimal(), true)
    }

    /// Factor x² - 1 near one. For very large inputs log(2x) has
    /// the required accuracy and avoids overflow in the square.
    fn inverse_hyperbolic(&mut self, x: &Decimal, cosine: bool) -> Decimal {
        if let Some(z) = self.nan(&[x]) {
            return z;
        }
        if cosine && x < &Decimal::ONE {
            return self.invalid();
        }
        if cosine && x == &Decimal::ONE {
            return Decimal::ZERO;
        }
        if x.is_infinite() || x.is_zero() {
            return self.round(x);
        }
        if self.negligible(x, 3) {
            return self.near(x, !x.neg);
        }
        let a = x.abs();
        let gap = if cosine && x.adjusted() == 0 {
            Some(Self::default().sub(x, &Decimal::ONE))
        } else {
            None
        };
        // The logarithm of 1 + t loses the zeros of t, for t near |x| or
        // the root of twice the gap.
        let (extra, lost) = gap.as_ref().map_or_else(
            || (3 * Self::zeros(x), Self::zeros(x)),
            |gap| (Self::zeros(gap), Self::zeros(gap)),
        );
        let op = if cosine {
            Inverse::Acosh
        } else {
            Inverse::Asinh
        };
        let op = Arg::new(x).map(|x| Op::Inverse(op, x));
        self.guarded(op, extra, lost, |w| {
            let z = if a.adjusted() > w.p as i64 {
                let l = w.ln(&a);
                let r = w.ln(&Decimal::from(2));
                w.add(&l, &r)
            } else {
                let m = if cosine {
                    let b = w.sub(&a, &Decimal::ONE);
                    let c = w.add(&a, &Decimal::ONE);
                    w.mul(&b, &c)
                } else {
                    w.fma(&a, &a, &Decimal::ONE)
                };
                let b = w.sqrt(&m);
                let c = w.add(&a, &b);
                w.ln(&c)
            };
            z.with_sign(x.neg)
        })
    }

    /// Inverse hyperbolic tangent, with poles at ±1.
    /// See [`Self::atanh_certified`] for a directed rounding check.
    pub fn atanh(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(z) = self.nan(&[&x]) {
            return z;
        }
        let a = x.abs();
        if a > Decimal::ONE {
            return self.invalid();
        }
        if a == Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(x.neg);
        }
        if x.is_zero() {
            return self.round(&x);
        }
        if self.negligible(&x, 3) {
            return self.near(&x, x.neg);
        }
        let op = Arg::new(&x).map(|x| Op::Inverse(Inverse::Atanh, x));
        let zeros = Self::zeros(&x);
        self.guarded(op, 3 * zeros, zeros, |w| {
            let p = w.add(&Decimal::ONE, &a);
            let q = w.sub(&Decimal::ONE, &a);
            let r = w.div(&p, &q);
            let l = w.ln(&r);
            w.div(&l, &Decimal::from(2)).with_sign(x.neg)
        })
    }
}

impl Context {
    /// Sine of pi times x with exact reduction of half-turns.
    pub fn sin_pi(&mut self, x: &impl Operand) -> Decimal {
        self.half_turn(&x.as_decimal(), false)
    }

    /// Cosine of pi times x with exact reduction of half-turns.
    pub fn cos_pi(&mut self, x: &impl Operand) -> Decimal {
        self.half_turn(&x.as_decimal(), true)
    }

    /// Reduce before multiplying by pi. Reflect near a zero of the
    /// requested function to avoid subtracting two rounded angles.
    fn half_turn(&mut self, x: &Decimal, cosine: bool) -> Decimal {
        if let Some(z) = self.nan(&[x]) {
            return z;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_integer() {
            let value = if cosine {
                Decimal::ONE.with_sign(x.exp <= 0 && x.coeff.discard(-x.exp, false).0.odd())
            } else {
                Decimal::ZERO.with_sign(x.neg)
            };
            return self.finish(value, false);
        }
        let mut w = Self {
            p: x.precision() + 2,
            ..Self::DEFAULT
        };
        let half = Decimal::new(5, 1);
        let places = (-x.exp).min(x.precision() as i64) as usize;
        let odd = !x.coeff.digit(places).is_multiple_of(2);
        let mut f = Decimal::raw(false, x.coeff.low(places), x.exp);
        let mut neg = odd ^ (x.neg && !cosine);
        if f > half {
            f = w.sub(&Decimal::ONE, &f);
            neg ^= cosine;
        }
        if f == half {
            let value = if cosine {
                Decimal::ZERO
            } else {
                Decimal::ONE.with_sign(neg)
            };
            return self.finish(value, false);
        }
        // Subtract only near the zero of cosine. Computing 0.5 - f
        // for a tiny f could round the argument to exactly 0.5.
        let direct_cos = cosine && f < Decimal::new(25, 2);
        if cosine && !direct_cos {
            f = w.sub(&half, &f);
        }
        if direct_cos && f.adjusted() < -(self.p as i64) - 8 {
            return self.near(&Decimal::ONE.with_sign(neg), !neg);
        }
        let extra = if direct_cos { 2 * Self::zeros(&f) } else { 0 };
        let op = if cosine { Trig::Cos } else { Trig::Sin };
        let op = Arg::new(x).map(|x| Op::HalfTurns(op, x));
        self.guarded(op, extra, 0, |work| {
            let pi = work.pi();
            let angle = work.mul(&pi, &f);
            let z = if direct_cos {
                work.cos(&angle)
            } else {
                work.sin(&angle)
            };
            z.with_sign(neg)
        })
    }

    /// Logarithm with finite positive base other than one.
    pub fn log_base(&mut self, x: &impl Operand, base: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        let b = base.as_decimal();
        if let Some(z) = self.nan(&[&x, &b]) {
            return z;
        }
        if b.neg || !b.is_finite() || b.is_zero() || *b == Decimal::ONE || (x.neg && !x.is_zero()) {
            return self.invalid();
        }
        let reverse = *b < Decimal::ONE;
        if x.is_infinite() || x.is_zero() {
            return Decimal::INFINITY.with_sign(reverse ^ x.is_zero());
        }
        if *x == Decimal::ONE {
            return Decimal::ZERO.with_sign(reverse);
        }
        if x == b {
            return Decimal::ONE;
        }
        if *b == Decimal::from(2) {
            return self.log2(x.as_ref());
        }
        if *b == Decimal::from(10) {
            return self.log10(x.as_ref());
        }
        let op = Arg::new(&x)
            .zip(Arg::new(&b))
            .map(|(x, b)| Op::LogBase(x, b));
        if let Some(z) = self.quick(op, false) {
            return z;
        }
        if let Some((n, d)) = rational(&x, &b) {
            return self.div(&Decimal::from(n), &Decimal::from(d));
        }
        self.guarded(None, 0, 0, |w| {
            let a = w.ln(x.as_ref());
            let d = w.ln(b.as_ref());
            w.div(&a, &d)
        })
    }

    /// Three-dimensional norm, rounded once in the direction of
    /// [`Context::rounding`]. Square the unsigned coefficients exactly,
    /// bounding the alignment for very distant terms by a guard window.
    pub fn hypot3(&mut self, x: &impl Operand, y: &impl Operand, z: &impl Operand) -> Decimal {
        let (a, b, c) = (x.as_decimal(), y.as_decimal(), z.as_decimal());
        let args = [a.as_ref(), b.as_ref(), c.as_ref()];
        if args.iter().any(|x| x.is_signaling()) {
            return self.nan(&args).unwrap_or(Decimal::NAN);
        }
        if args.iter().any(|x| x.is_infinite()) {
            return Decimal::INFINITY;
        }
        if let Some(n) = self.nan(&args) {
            return n;
        }
        let Some(high) = args
            .iter()
            .filter(|x| !x.is_zero())
            .map(|x| x.adjusted())
            .max()
        else {
            return Decimal::ZERO;
        };
        let mut e = high;
        let mut width = self.p;
        for x in args {
            if !x.is_zero() {
                e = e.min(x.exp);
                width = width.saturating_add(x.precision());
            }
        }
        if self.exact {
            if !fits(2 * high.abs_diff(e)) {
                return self.limit();
            }
        } else {
            e = e.max(high - 2 * width as i64 - 8);
        }
        let mut sum = Small(0);
        for x in args {
            if x.is_zero() {
                continue;
            }
            let square = x.coeff.square();
            let shift = 2 * (x.exp - e);
            let term = if shift >= 0 {
                square.scale(shift as usize)
            } else {
                let (q, lost, _) = square.discard(-shift, false);
                if lost { q.add(&Small(1)) } else { q }
            };
            sum = sum.add(&term);
        }
        self.sqrt_round(&Decimal::raw(false, sum, 2 * e), self.rounding)
    }

    /// Encode the direction of a correction smaller than the last
    /// input digit and all guard digits. Preserve directed rounding.
    pub(super) fn near(&mut self, x: &Decimal, negative: bool) -> Decimal {
        let e = x.exp.min(x.adjusted() - self.p as i64) - 5;
        self.add(x, &Decimal::raw(negative, Small(1), e))
    }
}

#[cfg(test)]
mod tests {
    use crate::{Context, Decimal, Status};

    #[test]
    fn guarded_refines_until_resolved() {
        let mut c = Context::DEFAULT;
        let first = c.p + 32;
        let one = Decimal::ONE;
        // The first approximation cannot decide between one and its
        // successor. The second one lies clearly above one.
        let above = |w: &mut Context| w.div(&Decimal::new(1, 50), &Decimal::from(3));
        let z = c.guarded(None, 0, 0, |w| {
            let digits = w.p as i32 - 1;
            if w.p == first {
                w.add(&one, &Decimal::new(1, digits))
            } else {
                assert_eq!(w.p, 2 * first);
                let gap = above(w);
                w.add(&one, &gap)
            }
        });
        assert_eq!(z, one);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);

        // A storage failure cannot become a result, whatever the value.
        for value in [Decimal::NAN, one.clone()] {
            let z = c.guarded(None, 0, 0, |w| {
                w.raise(Status::INSUFFICIENT_STORAGE);
                value.clone()
            });
            assert!(z.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
}
