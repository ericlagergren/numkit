//! Classify rational logarithms without expanding either radix exponent.

use core::mem::swap;

use num_integer::Integer;

use super::{BigUint, Float};

/// For x = a·2^e and b = c·2^f, with a and c odd, x^n = b^m
/// requires both a^n = c^m and en = fm. Outside the pure powers
/// of two the odd parts must be powers of one integer with m,n > 0.
pub(super) fn classify(x: &Float, b: &Float) -> Option<(i128, i128)> {
    let (e, f) = (i128::from(x.exp), i128::from(b.exp));
    match (x.sig == BigUint::ONE, b.sig == BigUint::ONE) {
        (true, true) => Some((e, f)),
        (false, false) if e.signum() == f.signum() => {
            let (m, n) = common_power(x.sig.clone(), b.sig.clone())?;
            (e * n == f * m).then_some((m, n))
        }
        _ => None,
    }
}

/// For a,b > 1, find m,n with a = d^m, b = d^n for a common integer d.
/// Maintain the original inputs as a^p b^q and a^s b^t. Both row sums
/// stay below the respective original bit lengths throughout.
fn common_power(mut a: BigUint, mut b: BigUint) -> Option<(i128, i128)> {
    debug_assert!(a > BigUint::ONE && b > BigUint::ONE);
    let (mut p, mut q, mut s, mut t) = (1, 0, 0, 1);
    while a != b {
        if a < b {
            swap(&mut a, &mut b);
            swap(&mut p, &mut q);
            swap(&mut s, &mut t);
        }
        // If a and b are powers of a common integer, b^k < a implies
        // divisibility by b^k. Batch exponent subtractions with
        // b^k < 2^(k bits(b)) ≤ 2^(bits(a)−1) ≤ a, or use b < a
        // directly when the bit lengths agree.
        let k = ((a.bits() - 1) / b.bits()).max(1);
        let (next, r) = if k == 1 {
            a.div_rem(&b)
        } else {
            a.div_rem(&num_traits::Pow::pow(&b, k))
        };
        if r != BigUint::ZERO {
            return None;
        }
        a = next;
        q += i128::from(k) * p;
        t += i128::from(k) * s;
    }
    Some((p + q, s + t))
}
