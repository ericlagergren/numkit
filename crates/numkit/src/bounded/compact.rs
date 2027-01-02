//! Shared digit count for coefficients that fit in one u128.

#[cfg(verus_keep_ghost)]
use vstd::{
    arithmetic::power::pow,
    array::ArrayAdditionalSpecFns,
    prelude::{
        SpecAdd, SpecBitOr, SpecEuclideanOrRealDiv, SpecMul, SpecOrd, SpecShr, SpecSub, int, nat,
        proof, verus_spec,
    },
};

#[cfg(verus_keep_ghost)]
use crate::{contract, dispatch, limb_loops, newton, short_division, term_math};

/// All powers of ten representable as unsigned 128-bit integers.
#[expect(
    clippy::indexing_slicing,
    reason = "the compiler evaluates the entire table at build time"
)]
#[cfg_attr(verus_keep_ghost, verus_spec(ensures short_division::table(&POW10)))]
pub(crate) const POW10: [u128; 39] = {
    let mut p = [1; 39];
    let mut i = 1;
    #[cfg(verus_keep_ghost)]
    proof! { vstd::arithmetic::power::lemma_pow0(10); }
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant 1 <= i <= 39, forall|j:int| 0 <= j < i ==> p[j] == pow(10,j as nat),
        decreases 39-i,
    ))]
    while i < 39 {
        #[cfg(verus_keep_ghost)]
        proof! {
            limb_loops::ten((i-1) as nat,i as nat);
            contract::power_bound(i as nat);
            assert(p[i-1] == pow(10,(i-1) as nat));
        }
        p[i] = p[i - 1] * 10;
        i += 1;
    }
    p
};

/// Check the decimal powers used by the digit and division proofs
/// in reverse, independently of the multiplication loop.
#[cfg(any(test, kani))]
const _: () = {
    let mut powers: &[u128] = &POW10;
    while let [rest @ .., x] = powers {
        if let [.., prev] = rest {
            assert!(*x / 10 == *prev && x.is_multiple_of(10));
        } else {
            assert!(*x == 1);
        }
        powers = rest;
    }
};

/// Count decimal digits, treating zero as a single digit.
#[inline]
#[expect(
    clippy::indexing_slicing,
    reason = "the bit length is at most 128, giving k <= 38"
)]
#[cfg_attr(verus_keep_ghost, verus_spec(d =>
    ensures term_math::length(x as int, d as int), 1 <= d <= 39,
        0 < x < newton::limit() ==> short_division::operand(x,d),
))]
pub(crate) const fn compact_digits(x: u128) -> usize {
    // Estimate the decimal length from the binary length, then
    // correct against a single power of ten. As in rdfp, setting
    // the low bit handles zero without crossing a power of ten.
    let v = x | 1;
    #[cfg(verus_keep_ghost)]
    proof! { assert(x | 1 != 0) by(bit_vector); dispatch::estimate(v); }
    let n = 128 - v.leading_zeros();
    let k = ((n * 1233) >> 12) as usize;
    let powers = &POW10;
    #[cfg(verus_keep_ghost)]
    proof! {
        assert(((n * 1233) as u32) >> 12 == ((n * 1233) as u32) / 4096) by(bit_vector)
            requires n <= 128;
        assert(k == n as int * 1233 / 4096);
        assert(powers[k as int] == pow(10,k as nat));
        vstd::arithmetic::power::lemma_pow0(10);
    }
    let d = k + (v >= powers[k]) as usize;
    #[cfg(verus_keep_ghost)]
    proof! { dispatch::restore(x,v,d); }
    d
}
