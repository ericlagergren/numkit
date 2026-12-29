//! Integer representatives shared with the polynomial multiplication benchmark.
use alloc::vec::Vec;

use num_bigint::{BigInt, BigUint};

use super::{Integer, Rational};

/// Least common denominator. Stop early if it already exceeds the
/// packing budget. Callers needing the exact value pass u64::MAX.
pub(super) fn common_denominator(a: &[Rational], max_bits: u64) -> BigUint {
    let mut d = BigUint::ONE;
    for x in a {
        if !x.denominator_limbs().eq([1]) {
            d = d.lcm(&x.denominator());
            if d.bits() > max_bits {
                break;
            }
        }
    }
    d
}

/// Scale just once per input coefficient before integer arithmetic.
pub(super) fn clear_denominators(a: &[Rational], d: &BigUint) -> Vec<BigInt> {
    if *d == BigUint::ONE {
        return a.iter().map(Rational::numerator).collect();
    }
    a.iter()
        .map(|x| x.numerator() * BigInt::from(d / x.denominator()))
        .collect()
}
