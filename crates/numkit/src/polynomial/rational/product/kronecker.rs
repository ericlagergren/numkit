//! Signed Kronecker slots shared by the operator and forced-backend benchmark.
use alloc::{vec, vec::Vec};

use num_bigint::{BigInt, BigUint, Sign};

use crate::Rational;

/// Integer coefficients, common denominator and largest absolute bit length.
pub(super) type Cleared = (Vec<BigInt>, BigUint, u64);

/// Evaluate at B = 256^width using signed slots, least significant first.
/// Each negative slot borrows one from its more significant neighbor.
fn pack(a: Vec<BigInt>, width: usize) -> BigInt {
    let mut bytes = vec![0; width * a.len()];
    let mut borrow = false;
    for (slot, mut x) in bytes.chunks_exact_mut(width).zip(a.into_iter().rev()) {
        if borrow {
            x -= 1u8;
        }
        borrow = x.sign() == Sign::Minus;
        if borrow {
            slot.fill(0xff);
        }
        let digits = x.to_signed_bytes_le();
        slot.split_at_mut(digits.len()).0.copy_from_slice(&digits);
    }
    BigInt::from_signed_bytes_le(&bytes)
}

/// Multiply two nonempty cleared polynomials with a chosen integer kernel.
/// Each output coefficient sums at most k products of magnitudes strictly
/// below 2^(a_bits + b_bits). A further sign bit makes every coefficient
/// strictly smaller than B/2 in magnitude, so decoding is unambiguous.
pub(super) fn multiply(
    (a, da, a_bits): Cleared,
    (b, db, b_bits): Cleared,
    integer: impl FnOnce(&BigUint, &BigUint) -> BigUint,
) -> Option<Vec<Rational>> {
    let k = a.len().min(b.len());
    let n = a.len() + b.len() - 1;
    let extra = k.ilog2() + u32::from(!k.is_power_of_two());
    let bits = a_bits + b_bits + u64::from(extra) + 1;
    let width = usize::try_from(bits.div_ceil(8)).ok()?;
    let size = n.checked_mul(width)?;
    if size > isize::MAX as usize {
        return None;
    }
    let x = pack(a, width);
    let y = pack(b, width);
    let z = BigInt::from_biguint(x.sign() * y.sign(), integer(x.magnitude(), y.magnitude()));
    let mut bytes = z.to_signed_bytes_le();
    bytes.resize(size, if z.sign() == Sign::Minus { 0xff } else { 0 });
    let denominator = da * db;
    let mut borrow = false;
    let mut out = Vec::with_capacity(n);
    for slot in bytes.chunks_exact(width) {
        let mut c = BigInt::from_signed_bytes_le(slot);
        let negative = c.sign() == Sign::Minus;
        if borrow {
            c += 1u8;
        }
        borrow = negative;
        out.push(Rational::from_ratio(c, denominator.clone()).ok()?);
    }
    out.reverse();
    Some(out)
}
