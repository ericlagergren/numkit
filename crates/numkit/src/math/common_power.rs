//! Classify rational logarithms without expanding either radix exponent.

use core::mem::swap;

use num_integer::Integer;

use crate::BigUint;

/// For a,b > 1, find m,n with a = d^m, b = d^n for a common integer d.
/// Maintain the original inputs as a^p b^q and a^s b^t. Both row sums
/// stay below the respective original bit lengths throughout.
pub(crate) fn common_power(mut a: BigUint, mut b: BigUint) -> Option<(i128, i128)> {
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
        // directly when the bit lengths agree. Even the largest
        // supported significand has fewer than 2^32 bits.
        let k = ((a.bits() - 1) / b.bits()).max(1) as u32;
        let (next, r) = if k == 1 {
            a.div_rem(&b)
        } else {
            a.div_rem(&b.pow(k))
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
