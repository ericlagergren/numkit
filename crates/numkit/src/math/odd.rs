//! Odd rational series shared by certified atan and logarithms.
//! See docs/math/odd-rational-series.md for the split invariant and error bounds.

use num_integer::Integer;
use num_traits::CheckedSub;

use crate::{BigUint, Coeff, Small};

/// Euclid with a bound on the reduced denominator. Each partial
/// denominator is a lower bound on the final one. In particular this
/// avoids a full GCD of two high-precision, essentially random inputs.
fn compact(n: &BigUint, d: &BigUint) -> Option<(u32, u32)> {
    let (mut a, mut b) = (n.clone(), d.clone());
    let (mut prev, mut den) = (0u32, 1u32);
    let (mut last, mut num) = (1u32, 0u32);
    while a != BigUint::ZERO {
        if b.bits() > a.bits() + 32 {
            return None;
        }
        let (q, r) = b.div_rem(&a);
        let q = u32::try_from(q).ok()?;
        (prev, den) = (den, den.checked_mul(q)?.checked_add(prev)?);
        (last, num) = (num, num.checked_mul(q)?.checked_add(last)?);
        (a, b) = (r, a);
    }
    Some((num, den))
}

/// For a block of m terms store B (the product of the odd indices),
/// P=a^(2m), D=B*b^(2m), and T such that T/D is the relative sum.
/// Restart each block at power zero with positive sign.
struct Block {
    /// Product of odd indices.
    b: Coeff,
    /// Numerator of the next relative power.
    p: Coeff,
    /// Common denominator including all powers of b².
    d: Coeff,
    /// Numerator of the relative sum.
    t: Coeff,
}

/// Form a balanced product and sum tree on the indicated index range.
fn split(a2: &Coeff, b2: &Coeff, start: usize, count: usize, alternating: bool) -> Block {
    if count == 1 {
        let b = Small(2 * start as u128 + 1);
        return Block {
            d: b.mul(b2),
            b,
            p: a2.clone(),
            t: b2.clone(),
        };
    }
    let m = count / 2;
    let l = split(a2, b2, start, m, alternating);
    let r = split(a2, b2, start + m, count - m, alternating);
    let left = l.t.mul(&r.d);
    let right = l.p.mul(&l.b).mul(&r.t);
    // Pairing consecutive decreasing terms proves nonnegativity,
    // including at nodes whose right block starts with a minus.
    let t = if alternating && m % 2 == 1 {
        left.sub(&right)
    } else {
        left.add(&right)
    };
    Block {
        b: l.b.mul(&r.b),
        p: if count == 2 * m {
            l.p.square()
        } else {
            l.p.mul(&r.p)
        },
        d: l.d.mul(&r.d),
        t,
    }
}

/// Enclose atan (alternating) or atanh for 0 < a/b <= 2^-gap <= 1/2.
/// The first omitted power times 4/3 is below one grid unit.
fn evaluate(
    a: Coeff,
    b: Coeff,
    gap: usize,
    bits: usize,
    alternating: bool,
) -> Option<(BigUint, BigUint)> {
    let count = bits.div_ceil(gap).div_ceil(2);
    // Bound the decimal width of D, the scaled dividend, and scratch
    // offsets. A failed plan leaves the original recurrence available.
    let width = b
        .digits()
        .checked_mul(2)?
        .checked_add(count.ilog10() as usize + 2)?;
    let digits = count
        .checked_mul(width)?
        .checked_add(b.digits())?
        .checked_add(bits)?;
    if digits > usize::MAX / 16 || !crate::coeff::fits(digits as u64) {
        return None;
    }
    let block = split(&a.square(), &b.square(), 0, count, alternating);
    let scaled = block.t.mul(&a).mul(&Small(2).pow(bits));
    let floor = scaled.div_rem(&block.d.mul(&b)).0.big();
    Some((
        floor.checked_sub(&BigUint::from(1u8)).unwrap_or_default(),
        floor + 2u8,
    ))
}

/// Prefer the specialized reciprocal split. For other short fractions
/// recover the exact reduced ratio, ignoring any common grid factor.
pub(super) fn short(
    n: &BigUint,
    d: &BigUint,
    bits: usize,
    alternating: bool,
) -> Option<(BigUint, BigUint)> {
    if bits < 4096 || *n == BigUint::ZERO {
        return None;
    }
    if let Some(pair) = super::work::reciprocal_series(n, d, bits, alternating) {
        return Some(pair);
    }
    let (a, b) = compact(n, d)?;
    let gap = (b / a).ilog2() as usize;
    evaluate(Small(a.into()), Small(b.into()), gap, bits, alternating)
}

/// Telescope ln(m) for 1 <= m < 2 or atan(m) for 0 <= m <= 1/2.
/// Each prefix is the exact truncation of m to the given binary grid.
/// Both functions have slope at most one on their respective domains.
pub(super) fn prefix(
    n: &BigUint,
    d: &BigUint,
    bits: usize,
    atan: bool,
) -> Option<(BigUint, BigUint)> {
    if !(4096..=usize::MAX / 16).contains(&bits) {
        return None;
    }
    if n == d {
        return Some((BigUint::ZERO, BigUint::ZERO));
    }
    let (fixed, _) = crate::coeff::wide::quotient(&(n << bits), d);
    let mut prev = BigUint::from(u8::from(!atan));
    let mut lo = BigUint::ZERO;
    let mut hi = BigUint::from(1u8);
    let mut start = 0;
    while start < bits {
        let end = bits.min(2 * start.max(1));
        let current = &fixed >> (bits - end);
        let aligned = &prev << (end - start);
        if current != aligned {
            let delta = &current - &aligned;
            let (a, b, minimum) = if atan {
                // (x-y)/(1+xy). Cancel the common binary shift
                // before multiplying the two unaligned prefixes.
                let product = crate::coeff::wide::multiply(&current, &prev);
                let divisor = (BigUint::from(1u8) << (end + start)) + product;
                (delta << start, divisor, start.max(1))
            } else {
                // (x-y)/(x+y), with x+y >= 2.
                (delta, &current + &aligned, start + 1)
            };
            // Tighten the bound for runs of zero bits. Once the
            // first omitted power is tiny, avoid the split entirely.
            let gap = minimum.max((b.bits() - a.bits() - 1) as usize);
            let (l, h) = if gap >= bits.div_ceil(2) {
                let (floor, _) = crate::coeff::wide::quotient(&(a << bits), &b);
                (
                    floor.checked_sub(&BigUint::from(1u8)).unwrap_or_default(),
                    floor + 2u8,
                )
            } else {
                evaluate(a.into(), b.into(), gap, bits, atan)?
            };
            let shift = usize::from(!atan);
            lo += l << shift;
            hi += h << shift;
        }
        prev = current;
        start = end;
    }
    Some((lo, hi))
}

#[cfg(test)]
mod tests {
    use super::compact;
    use crate::{BigUint, coeff::ten};

    /// A unit perturbation of a large multiple must defeat the short path.
    #[test]
    fn exact_reduction_only() {
        let s = ten(1600);
        for (a, b) in [(7u32, 27u32), (37, 100), (2, u32::MAX)] {
            assert_eq!(compact(&(&s * a), &(&s * b)), Some((a, b)));
            assert_eq!(compact(&(&s * a + 1u8), &(&s * b)), None);
        }
        assert_eq!(compact(&BigUint::from(1u8), &s), None);
    }
}
