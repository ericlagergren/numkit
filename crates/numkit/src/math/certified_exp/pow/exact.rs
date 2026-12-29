//! Powers with an integer certificate. Keep preferred integer exponents
//! distinct from the full-width decimal fractional-power convention.

use num_traits::{Pow, ToPrimitive};

use crate::{
    BigUint, Coeff, Context, Decimal, MAX_EXPONENT, Small, Status,
    coeff::{fits, fives},
    math::certified_log::factors,
};

/// Clipping this far outside the global range cannot affect a final
/// projection. All retained coefficients are much shorter than the gap.
fn bounded(e: i128) -> i64 {
    const B: i128 = 2 * MAX_EXPONENT as i128;
    e.clamp(-B, B) as i64
}

/// Whether the allocator can supply the digits of m^n.
pub(in crate::math) fn power_fits(m: &Coeff, n: u64) -> bool {
    // m < 2^bits and log10(2) < 0.30103.
    let bits = match m {
        Small(v) => u128::from(128 - v.leading_zeros()),
        Coeff::Large(w) => 64 * w.len() as u128,
    };
    let digits = (bits * u128::from(n))
        .saturating_mul(30_103)
        .div_ceil(100_000);
    u64::try_from(digits).is_ok_and(fits)
}

/// For an integer exponent produce an exact product or reciprocal when
/// it could terminate at p digits. None proves an inexact projection.
fn integer(cx: &mut Context, x: &Decimal, y: &Decimal, neg: bool) -> Option<Decimal> {
    let zeros = x.trailing_zeros();
    let digits = x.precision() - zeros;
    let ten = digits == 1 && x.coeff.digit(zeros) == 1;
    // An unrepresentable exponent makes every product too long and
    // saturates every nonzero base-ten exponent after multiplication.
    let n = i64::try_from(y).unwrap_or(if y.neg { i64::MIN } else { i64::MAX });
    if n == 1 {
        return Some(cx.round(x));
    }
    let count = n.unsigned_abs();
    // For the stripped coefficient m > 1, m ≥ 2^digits. For a terminating
    // reciprocal, m is 2^r or 5^r with r ≥ digits, so its stripped
    // coefficient also grows at least this fast.
    if !ten && !cx.exact && count > (4 * cx.p / digits) as u64 {
        return None;
    }
    let e = i128::from(x.exp) + zeros as i128;
    let product = if ten {
        Small(1)
    } else {
        let m = x.coeff.discard(zeros as i64, false).0;
        let Ok(exponent) = usize::try_from(count) else {
            return Some(cx.limit());
        };
        if !power_fits(&m, count) {
            return Some(cx.limit());
        }
        m.pow(exponent)
    };
    let exp = bounded(e * i128::from(count));
    if y.neg {
        let denominator = Decimal::raw(neg, product, exp);
        return Some(cx.div(&Decimal::ONE, &denominator));
    }
    // Keep at most one extra zero past precision to signal Rounded.
    // Exact contexts must retain every preferred zero.
    let pad = zeros.saturating_mul(usize::try_from(count).unwrap_or(usize::MAX));
    let keep = if cx.exact {
        // Saturated padding plus even a one-digit product cannot fit.
        if !product
            .digits()
            .checked_add(pad)
            .is_some_and(|d| fits(d as u64))
        {
            return Some(cx.limit());
        }
        pad
    } else {
        pad.min((cx.p + 1).saturating_sub(product.digits()))
    };
    Some(cx.finish(
        Decimal::raw(neg, product.scale(keep), exp - keep as i64),
        false,
    ))
}

/// What the factors of x prove about a power with a rational exponent.
pub(in crate::math) enum Rational {
    /// The exact value, without trailing zeros.
    Exact(Decimal),
    /// A terminating value with more than p + 1 digits, or more than the
    /// allocator can supply.
    Long,
    /// A repeating or irrational value.
    Endless,
}

/// Integer n-th root of a > 1, if a is a perfect power.
fn perfect_root(a: &BigUint, n: u64) -> Option<BigUint> {
    // Any other root is at least two.
    if n >= a.bits() {
        return None;
    }
    let bits = a.bits().div_ceil(n);
    if n <= bits.max(32)
        && let Ok(degree) = u32::try_from(n)
    {
        let root = a.nth_root(degree);
        return (Pow::pow(&root, degree) == *a).then_some(root);
    }
    // For large degrees Newton iteration can take more steps than
    // there are bits in the root. Search the integer interval directly,
    // keeping lo^n <= a < hi^n. This also covers degrees beyond u32.
    let mut lo = BigUint::ONE << (bits - 1);
    let mut hi = BigUint::ONE << bits;
    while &hi - &lo > BigUint::ONE {
        let mid = (&lo + &hi) >> 1usize;
        match Pow::pow(&mid, n).cmp(a) {
            core::cmp::Ordering::Equal => return Some(mid),
            core::cmp::Ordering::Less => lo = mid,
            core::cmp::Ordering::Greater => hi = mid,
        }
    }
    (Pow::pow(&lo, n) == *a).then_some(lo)
}

/// Classify |x|^(m/n), or its reciprocal, for |x| other than zero and
/// coprime positive m and n.
///
/// Write |x| = 2^u 5^v a with gcd(a, 10) = 1. Since m and n are coprime,
/// the power is rational iff |x| is the n-th power of a rational number,
/// that is iff n divides u and v and a = b^n. The result is then the m-th
/// power or its reciprocal of 2^(u/n) 5^(v/n) b. The valuations stay below
/// 2^62.
pub(in crate::math) fn rational_power(
    p: usize,
    x: &Decimal,
    m: u64,
    n: u64,
    reciprocal: bool,
) -> Rational {
    let (u, v, a) = factors(x);
    let degree = i128::from(n);
    if u % degree != 0 || v % degree != 0 {
        return Rational::Endless;
    }
    let one = BigUint::from(1u8);
    let b = if n == 1 || a == one {
        a
    } else if let Some(b) = perfect_root(&a, n) {
        b
    } else {
        return Rational::Endless;
    };
    if reciprocal && b != one {
        return Rational::Endless;
    }
    let power = if reciprocal {
        -i128::from(m)
    } else {
        i128::from(m)
    };
    let (u, v) = (u / degree * power, v / degree * power);
    let e = u.min(v);
    // The coefficient 2^(u-e) 5^(v-e) b^m does not end in zero.
    // Compare a lower bound of its length in bits with 10^(p+1) < 2^(4p+4).
    let (twos, fives) = ((u - e) as u128, (v - e) as u128);
    let factor = if b == one { 0 } else { m };
    let bits = twos + 2 * fives + u128::from(factor) * u128::from(b.bits() - 1);
    if bits > 4 * (p as u128 + 1) || !fits(bits as u64) {
        return Rational::Long;
    }
    let coeff = (Pow::pow(&BigUint::from(5u8), fives as u64) * Pow::pow(&b, factor)) << twos;
    let z = Decimal::raw(false, coeff.into(), bounded(e));
    if z.precision() <= p + 1 {
        Rational::Exact(z)
    } else {
        Rational::Long
    }
}

/// Reduce a nonintegral |y| to a fraction in lowest terms. The denominator
/// is at least 2^k for k fractional digits after the trailing zeros. `None`
/// means that it exceeds 2^62 and thus every valuation of a decimal.
fn fraction(y: &Decimal) -> Option<(u64, u64)> {
    let zeros = y.trailing_zeros();
    let k = u64::try_from(-(y.exp + zeros as i64)).ok()?;
    if k > 62 {
        return None;
    }
    let mut m = y.coeff.discard(zeros as i64, false).0.big();
    let twos = m.trailing_zeros().unwrap_or(0).min(k);
    m >>= twos;
    let n = 5u64.checked_pow((k - fives(&mut m, k)) as u32)?;
    let n = n.checked_mul(1 << (k - twos))?;
    // A larger numerator saturates every product with a nonzero factor.
    Some((m.to_u64().unwrap_or(u64::MAX), n))
}

impl Context {
    /// Integral power of a finite nonzero base with the given result sign.
    /// `None` proves that the result has more than p + 1 digits, so that it
    /// is neither representable nor a midpoint.
    pub(in crate::math) fn integer_power(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        neg: bool,
    ) -> Option<Decimal> {
        // An exact product or reciprocal below Etiny can set
        // SUBNORMAL before discovering it cannot be stored.
        let mut trial = *self;
        trial.clear_status();
        let z = integer(&mut trial, x, y, neg)?;
        if trial.status().contains(Status::INSUFFICIENT_STORAGE) {
            return Some(self.limit());
        }
        self.raise(trial.status());
        Some(z)
    }

    /// Fractional power of a positive finite base other than one, if it is
    /// representable or a midpoint at p digits. `None` proves the contrary.
    pub(in crate::math) fn fractional_power(
        &mut self,
        x: &Decimal,
        y: &Decimal,
    ) -> Option<Decimal> {
        let (m, n) = fraction(y)?;
        let Rational::Exact(exact) = rational_power(self.p, x, m, n, y.neg) else {
            return None;
        };
        let mut trial = *self;
        trial.clear_status();
        // Full padding already puts the result below Etop. A clamp on an
        // intermediate exact root would introduce a spurious condition.
        trial.clamp = false;
        let mut z = trial.finish(exact, false);
        let flags = trial.status();
        if z.is_finite() && !z.is_zero() {
            let room = usize::try_from(z.exp - self.etiny()).unwrap_or(usize::MAX);
            let add = room.min(self.p - z.precision());
            z.coeff = z.coeff.scale(add);
            z.exp -= add as i64;
        }
        // Decimal fractional powers signal both conditions even for
        // representable values. Tininess is detected before rounding.
        self.raise(flags | Status::ROUNDED | Status::INEXACT);
        if flags.contains(Status::SUBNORMAL) {
            self.raise(Status::UNDERFLOW);
        }
        Some(z)
    }
}
