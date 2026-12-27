//! Directed logarithms to a finite positive base other than one.
//! Recognize every rational answer before enclosing an irrational one.

use super::{
    Answer, Bits256, Bounds, INVALID, Kind, Layout, Math, Op, Rounding, Status, UNCERTAIN, Value,
    Word, ceil, fine, infinity, integer, logarithm, order, product, quiet, quotient, regular,
    small,
};

/// Split a positive finite decimal into 2^a 5^b times a positive integer
/// coprime to ten. The decimal exponent contributes to both valuations.
fn factors(x: Word) -> (i64, i64, Bits256) {
    let twos = x.coeff.trailing_zeros();
    let mut m = x.coeff >> twos;
    let mut fives = 0;
    loop {
        let (q, r) = m.div_rem(Bits256::from(5u8));
        if r != Bits256::ZERO {
            return (x.exp + twos as i64, x.exp + fives, m);
        }
        m = q;
        fives += 1;
    }
}

/// For a,b > 1, determine whether a and b are powers of a common integer.
/// Maintain original operands a^p b^q and a^s b^t. If a common root exists,
/// the larger power must be divisible by the smaller one. Each step reduces
/// one operand by at least a factor of two. Since both stay above one,
/// each row sum stays below the original operand's bit length.
fn common_power(mut a: Bits256, mut b: Bits256) -> Option<(i64, i64)> {
    let (mut p, mut q, mut s, mut t) = (1, 0, 0, 1);
    while a != b {
        if a > b {
            let (v, r) = a.div_rem(b);
            if r != Bits256::ZERO {
                return None;
            }
            a = v;
            q += p;
            t += s;
        } else {
            let (v, r) = b.div_rem(a);
            if r != Bits256::ZERO {
                return None;
            }
            b = v;
            p += q;
            s += t;
        }
    }
    Some((p + q, s + t))
}

/// For positive x,b distinct from one, log_b(x)=n/d iff x^d=b^n.
/// Test the factors separately without expanding either decimal exponent.
fn rational(x: Word, base: Word) -> Option<(i64, i64)> {
    let (u, v, a) = factors(x);
    let (s, t, b) = factors(base);
    let (n, d) = match (a == Bits256::ONE, b == Bits256::ONE) {
        (true, true) => {
            if s != 0 {
                (u, s)
            } else {
                (v, t)
            }
        }
        (false, false) => common_power(a, b)?,
        _ => return None,
    };
    (u * d == s * n && v * d == t * n).then_some((n, d))
}

/// Enclose the absolute natural logarithm as m * 10^(e-150) with
/// 10^150 <= m < 2*10^151. Keep the exact decade of the distance
/// from one when the normal-scale subtraction would lose precision.
fn normalized(x: Word) -> Option<(Bounds, i64)> {
    let (mut v, mut e) = if let Some((below, d)) = small::near_one(x.wide().m, x.exp) {
        let [a, b, c, d, ..] = d.into_limbs();
        let gap = Word::new(below, Bits256::from_limbs([a, b, c, d]), x.exp);
        let factor = small::growth(small::fixed(gap.wide().m, gap.exp), below, true);
        (fine(gap, factor), order(gap))
    } else {
        let decade = order(x);
        (
            logarithm(Bounds::decimal(x, -decade), decade).1,
            small::EXTRA,
        )
    };
    if v.lo.is_zero() {
        return None;
    }
    let one = small::one();
    while v.lo < one {
        v = v.shift(1);
        e -= 1;
    }
    Some((v, e))
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// The quotient is positive after extracting the signs of the logs.
    /// Scaling the normalized numerator costs at most 302 digits in 1024
    /// bits. Both outward quotients fit the 512-bit rounding input.
    fn log_ratio(self, x: Word, base: Word, neg: bool, r: Rounding) -> Answer {
        let (Some((a, e)), Some((b, k))) = (normalized(x), normalized(base)) else {
            return UNCERTAIN;
        };
        let v = Bounds {
            lo: quotient(product(a.lo, small::one()), b.hi),
            hi: ceil(product(a.hi, small::one()), b.lo),
        };
        self.decide(neg, v, e - k - small::EXTRA, r)
    }

    /// Classify special and rational results independently of approximation.
    pub(in crate::interchange) fn log_base(self, x: Word, base: Word, r: Rounding) -> Answer {
        if matches!(x.kind, Kind::Signaling)
            || (matches!(x.kind, Kind::Quiet) && !matches!(base.kind, Kind::Signaling))
        {
            return quiet(x);
        }
        if matches!(base.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(base);
        }
        let one = Word::finite(false, 1, 0);
        if base.neg || !regular(base) || base.magnitude(one).is_eq() {
            return INVALID;
        }
        let below = base.magnitude(one).is_lt();
        if matches!(x.kind, Kind::Finite) && x.coeff.is_zero() {
            return infinity(!below, Status::DIVISION_BY_ZERO);
        }
        if x.neg {
            return INVALID;
        }
        if matches!(x.kind, Kind::Infinite) {
            return infinity(below, Status::EMPTY);
        }
        let side = x.magnitude(one);
        if side.is_eq() {
            return integer(false, 0);
        }
        if let Some((n, d)) = rational(x, base) {
            let a = Word::finite(n < 0, n.unsigned_abs() as u128, 0);
            let b = Word::finite(d < 0, d.unsigned_abs() as u128, 0);
            let q = Value::guarded_quotient(a.wide(), b.wide(), T::P as i64 + 1);
            return Word::round_value::<T, N>(&q, r);
        }
        if let Some(answer) = self.attempt(Op::LogBase(x.arg(), base.arg()), r) {
            return answer;
        }
        self.log_ratio(x, base, side.is_lt() ^ below, r)
    }
}
