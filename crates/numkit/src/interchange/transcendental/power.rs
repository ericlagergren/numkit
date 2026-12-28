//! GDA power and IEEE powr. Resolve exact cases first, then enclose exp(y ln |x|).
//! See docs/power.md for the error and size bounds.

use super::{
    Answer, Bounds, INVALID, Int, Kind, Layout, Math, Rounding, Status, UNCERTAIN, UNIT, Value,
    Wide, Word, div_rem, elementary, extend, infinity, integer, logarithm, lt, narrow, order,
    product, ten, word,
};
use crate::{
    elementary::{Output, arith::by_word},
    limbs,
};

mod turns;
pub(crate) use turns::{fixed_sinc, fixed_turn};

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// The fields of a GDA power and its conditions.
    pub(in crate::interchange) const fn power(self, x: Word, y: Word, r: Rounding) -> Answer {
        let (a, b) = (x.elementary(), y.elementary());
        let neg = match elementary::power_start(a, b) {
            Ok(z) => {
                let extra = elementary::power_status(&a, &b, &z);
                let (v, mut f) = match z {
                    Output::Finite(v) => self.round(&v, r),
                    Output::Special(v) => return (v, extra),
                    Output::Range => return UNCERTAIN,
                };
                if f.contains(Status::SUBNORMAL) && extra.contains(Status::INEXACT) {
                    f.0 |= Status::UNDERFLOW.0;
                }
                return (v, Status(f.0 | extra.0));
            }
            Err(sign) => sign,
        };

        self.approximate_power(x, y, neg, r)
    }

    /// The real power exp(y ln x). NaNs take precedence over domain errors.
    pub(in crate::interchange) const fn powr(self, x: Word, y: Word, r: Rounding) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling)
            || matches!(y.kind, Kind::Quiet | Kind::Signaling)
        {
            return self.power(x, y, r);
        }
        let zero = matches!(x.kind, Kind::Finite) && x.coeff.const_is_zero();
        if x.neg && !zero {
            return INVALID;
        }
        if zero || matches!(x.kind, Kind::Infinite) {
            if matches!(y.kind, Kind::Finite) {
                if y.coeff.const_is_zero() {
                    return INVALID;
                }
                if zero && y.neg {
                    return infinity(false, Status::DIVISION_BY_ZERO);
                }
            }
            return if zero == y.neg {
                infinity(false, Status::EMPTY)
            } else {
                integer(false, 0)
            };
        }
        if matches!(y.kind, Kind::Infinite) && x.magnitude(Word::finite(false, 1, 0)).is_eq() {
            return INVALID;
        }

        match elementary::power_start(x.elementary(), y.elementary()) {
            Ok(Output::Finite(mut v)) => {
                // Remove GDA padding from exact roots before rounding. A
                // fractional exponent alone is no reason to raise inexact.
                if !v.tail && v.e < 0 && !v.exact_zero() {
                    v.strip(-v.e);
                }
                self.round(&v, r)
            }
            Ok(Output::Special(v)) => (v, Status::EMPTY),
            Ok(Output::Range) => UNCERTAIN,
            Err(neg) => self.approximate_power(x, y, neg, r),
        }
    }

    /// Enclose a nonzero finite power after resolving every possible tie.
    const fn approximate_power(self, x: Word, y: Word, neg: bool, r: Rounding) -> Answer {
        let e = order(x);
        let below = (e < 0) ^ y.neg;
        // |ln |x|| > 10^-71 for any nonunit word, and < 4,000,000.
        if order(y) > 78 {
            return self.round(&extreme(neg, below), r);
        }
        if order(y) < -90 {
            return self.beside(Word::finite(neg, 1, 0), !below, r);
        }
        let (_, l) = logarithm(Bounds::decimal(x, -e), e);
        let m = extend(y.coeff);
        let v = Bounds {
            lo: product(l.lo, m),
            hi: product(l.hi, m),
        }
        .shift(y.exp);
        if let Some(answer) = self.bounded_power(neg, below, v, r) {
            return answer;
        }
        let log = log_abs(extend(x.coeff), x.precision() as i64, e);
        let c = extend(y.coeff);
        let arg = if y.exp < 0 {
            ratio(log, c, ten(-y.exp))
        } else {
            product(product(log, c), ten(y.exp))
        };
        let scale = ten(if order(y) < 0 { 0 } else { order(y) + 1 });
        self.refined_power(neg, below, arg, scale, r)
    }

    /// Round exp(v), or its reciprocal, when the 128-place window decides.
    /// The value has to be irrational or too long for a tie.
    pub(super) const fn bounded_power(
        self,
        neg: bool,
        below: bool,
        v: Bounds,
        r: Rounding,
    ) -> Option<Answer> {
        let limit = product(word(6_000_000), super::ONE);
        if lt(limit, v.lo) {
            return Some(self.round(&extreme(neg, below), r));
        }
        if lt(v.hi, ten(48)) {
            return Some(self.beside(Word::finite(neg, 1, 0), !below, r));
        }
        // Even after scaling by y the width is below 10^-40.
        let (mut z, mut k) = v.exp();
        if below {
            z = UNIT.ratio(z);
            k = -k;
        }
        let answer = self.decide(neg, z, k, r);
        if answer.1.contains(Status::INSUFFICIENT_STORAGE) {
            return None;
        }
        Some(answer)
    }

    /// Round exp(arg / Q), or its reciprocal, in the second workspace. The
    /// argument errs by less than 2^34 units times a scale of at least one.
    pub(super) const fn refined_power(
        self,
        neg: bool,
        below: bool,
        arg: Int,
        scale: Int,
        r: Rounding,
    ) -> Answer {
        let (lo, hi) = refine(arg, scale, neg, below);
        self.agree(lo, hi, r)
    }
}

/// A magnitude beyond the range of every word.
const fn extreme(neg: bool, below: bool) -> Value {
    Value::new(neg, Wide::ONE, if below { -2_000_000 } else { 2_000_000 })
}

/// One at the second working precision, just under 289 decimal places.
const Q: Int = Int::ONE.wrapping_shl(960);

mod shifted_log;
pub(crate) use shifted_log::{InverseHyperbolic, fixed_log};

/// Floor of a*b/d. All quotients fit 16 limbs.
const fn ratio(a: Int, b: Int, d: Int) -> Int {
    let (lo, hi) = limbs::mul(a.into_limbs(), b.into_limbs());
    debug_assert!(lt(Int::from_limbs(hi), d));
    Int::from_limbs(limbs::divide((lo, hi), d.into_limbs()).quotient)
}

/// Floor of a*b/Q, with both operands already scaled.
const fn times(a: Int, b: Int) -> Int {
    let (lo, hi) = limbs::mul(a.into_limbs(), b.into_limbs());
    Int::from_limbs(limbs::shift_right(lo, hi, 960))
}

/// 2 atanh(1/n), for the two reduction constants only.
const fn constant(n: u64) -> Int {
    let mut p = by_word(Q, n);
    let mut sum = Int::ZERO;
    let mut k = 1;
    while !p.const_is_zero() {
        sum = sum.wrapping_add(by_word(p, k));
        p = by_word(p, n * n);
        k += 2;
    }
    sum.wrapping_shl(1)
}

/// ln(2) = 2 atanh(1/3).
const TWO: Int = constant(3);
/// ln(10) = 3 ln(2) + ln(5/4).
const TEN: Int = product(word(3), TWO).wrapping_add(constant(9));

/// Magnitude of the logarithm in units of 2^-960, for a coefficient of up to
/// 282 digits and the exponent of its first digit.
pub(super) const fn log_abs(n: Int, digits: i64, e: i64) -> Int {
    let mut d = ten(digits - 1);
    let mut log = Int::ZERO;
    while !lt(n, d.wrapping_shl(1)) {
        d = d.wrapping_shl(1);
        log = log.wrapping_add(TWO);
    }
    let mut p = ratio(n.wrapping_sub(d), Q, n.wrapping_add(d));
    let square = times(p, p);
    let mut k = 1;
    while !p.const_is_zero() {
        log = log.wrapping_add(by_word(p, k).wrapping_shl(1));
        p = times(p, square);
        k += 2;
    }
    let decades = product(word(e.unsigned_abs()), TEN);
    if e < 0 {
        decades.wrapping_sub(log)
    } else {
        decades.wrapping_add(log)
    }
}

/// Base for an allocation-free fixed or runtime exponential.
#[derive(Clone, Copy, Debug)]
pub(crate) enum ExpBase {
    /// e raised to the input.
    Natural,
    /// Two raised to the input.
    Binary,
    /// Ten raised to the input.
    Decimal,
}

impl ExpBase {
    /// Natural logarithm of the base in units of 2^-960.
    const fn log(self) -> Int {
        match self {
            Self::Natural => Q,
            Self::Binary => TWO,
            Self::Decimal => TEN,
        }
    }
}

/// Bound b^x on signed fixed/runtime inputs for b in {e, 2, 10}.
/// 10^-90 <= |x| < 10^11, so -166 <= x.e <= 10. Scaling
/// the log and subtracting decades each cost <2^50 units of
/// 2^-960. The reduced exponential and its series fit 2^57.
pub(crate) const fn fixed_exp_bounds(x: Value, base: ExpBase) -> (Value, Value) {
    refine(argument(x, base), word(1 << 16), false, x.neg)
}

/// |x| ln b in units of 2^-960. Same limits as fixed_exp_bounds.
const fn argument(x: Value, base: ExpBase) -> Int {
    let log = base.log();
    let c = extend(x.m);
    if x.e < 0 {
        ratio(log, c, ten(-x.e))
    } else {
        product(log, product(c, ten(x.e)))
    }
}

/// Enclose |b^x-1| / 10^a for a = adjusted(x) <= -3, carrying
/// the sign and decade separately. The first term is p < 24 and
/// each subsequent term shrinks by at least 64. See stable-logs.md.
pub(crate) const fn fixed_exp_m1_bounds(x: Value, base: ExpBase) -> (Value, Value) {
    let a = x.adjusted();
    let log = base.log();
    let p = ratio(log, extend(x.m), ten(a - x.e));
    // 24 Q < 10^291. Never expand a power at a remote scale.
    let t = if a <= -291 {
        Int::ZERO
    } else {
        div_rem(p, ten(-a)).0
    };
    let mut sum = p;
    let mut term = p;
    let mut k = 2;
    while !term.const_is_zero() {
        term = by_word(times(term, t), k);
        sum = if x.neg && k.is_multiple_of(2) {
            sum.wrapping_sub(term)
        } else {
            sum.wrapping_add(term)
        };
        k += 1;
    }
    let error = word(1 << 20);
    (
        endpoint(sum.wrapping_sub(error), a, x.neg),
        endpoint(sum.wrapping_add(error), a, x.neg),
    )
}

/// Transfer an endpoint with its first 100 fractional digits and an exact
/// sticky bit. No destination rounding boundary needs that many digits.
const fn endpoint(m: Int, e: i64, neg: bool) -> Value {
    let (lo, hi) = limbs::mul(m.into_limbs(), ten(100).into_limbs());
    let digits = Int::from_limbs(limbs::shift_right(lo, hi, 960));
    let mut v = Value::new(neg, narrow(digits), e - 100);
    v.tail = !Int::from_limbs(lo).wrapping_shl(64).const_is_zero();
    v
}

/// Recompute a difficult rounding independently of the 128-place window.
const fn refine(arg: Int, scale: Int, neg: bool, below: bool) -> (Value, Value) {
    let (m, e) = reduced_exp(arg, below);
    let error = product(word(1 << 41), scale);
    (
        endpoint(m.wrapping_sub(error), e, neg),
        endpoint(m.wrapping_add(error), e, neg),
    )
}

/// Exponential center and the corresponding power of ten.
const fn reduced_exp(arg: Int, below: bool) -> (Int, i64) {
    let (q, mut rem) = div_rem(arg, TEN);
    let mut e = q.as_limbs()[0] as i64;
    if below {
        rem = TEN.wrapping_sub(rem);
        e = -1 - e;
    }
    let t = rem.wrapping_shr(8);
    let mut m = Q;
    let mut term = Q;
    let mut k = 1;
    while !term.const_is_zero() {
        term = by_word(times(term, t), k);
        m = m.wrapping_add(term);
        k += 1;
    }
    let mut i = 0;
    while i < 8 {
        m = times(m, m);
        i += 1;
    }
    (m, e)
}

/// Hyperbolic functions using one reduced exponential.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Hyperbolic {
    /// Hyperbolic sine.
    Sinh,
    /// Hyperbolic cosine.
    Cosh,
    /// Hyperbolic tangent.
    Tanh,
}

impl Hyperbolic {
    /// Bound the magnitudes for 10^-42 <= |x| < 10^11. The caller
    /// handles |x| >= 100 separately for tanh. See stable-logs.md.
    pub(crate) const fn bounds(self, x: Value) -> (Value, Value) {
        // exp(|x|) = u * 10^n with u at least one on the working
        // grid. Put exp(-|x|) on the same scale as v = 10^(-2n)/u.
        let (u, n) = reduced_exp(argument(x, ExpBase::Natural), false);
        let v = if n >= 146 {
            // 10^-292 is below one working unit.
            Int::ZERO
        } else {
            div_rem(ratio(Q, Q, u), ten(2 * n)).0
        };
        let sum = u.wrapping_add(v);
        let diff = u.wrapping_sub(v);
        let (mut m, e) = match self {
            Self::Sinh => (diff.wrapping_shr(1), n),
            Self::Cosh => (sum.wrapping_shr(1), n),
            Self::Tanh => (ratio(diff, Q, sum), 0),
        };
        // Reciprocal and quotient have positive denominators. The
        // 2^57-unit input error grows to less than 2^62 units.
        let mut error = word(1 << 62);
        let mut shift = 0;
        while shift < 43 && lt(m, Q) {
            m = product(m, word(10));
            error = product(error, word(10));
            shift += 1;
        }
        let neg = x.neg && !matches!(self, Self::Cosh);
        (
            endpoint(m.wrapping_sub(error), e - shift, neg),
            endpoint(m.wrapping_add(error), e - shift, neg),
        )
    }
}

/// Enclose a power of a fixed-format value after resolving exact cases.
/// |ln x| < 2^33 and m <= 2^31, so even before division by n the
/// product in units of 2^-960 fits in 1024 bits. See docs/math/roots.md.
pub(crate) const fn fixed_power_bounds(
    x: Value,
    m: u32,
    n: u32,
    reciprocal: bool,
) -> (Value, Value) {
    let e = x.adjusted();
    let log = log_abs(extend(x.m), crate::bounded::digits(x.m), e);
    let arg = by_word(product(log, word(m as u64)), n as u64);
    let below = (e < 0) ^ reciprocal;
    if !lt(arg, Q.wrapping_shl(33)) {
        // Absolute argument error is below one. Either magnitude is
        // beyond every scale by more than a billion decimal decades.
        let v = Value::new(x.neg, Wide::ONE, if below { -(1 << 40) } else { 1 << 40 });
        return (v, v);
    }
    // The signed 32-bit scale budget adds 12 guard bits to the
    // interchange allowance. Division by n cannot amplify the error.
    refine(arg, word(4096 * m as u64), x.neg, below)
}
