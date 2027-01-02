//! Executable predicates shared by Kani's U512 harnesses and the Verus model.
//! This module does not participate in normal builds.
#[cfg(verus_keep_ghost)]
use vstd::{
    arithmetic::power::pow,
    array::ArrayAdditionalSpecFns,
    prelude::{SpecAdd, SpecMul, SpecOrd, SpecSub, int, nat, proof, verus_spec},
};

use super::limbs;
#[cfg(verus_keep_ghost)]
use crate::{
    limb_loops,
    limb_math::{self, high},
    limb_rounding::counted,
    term_math,
};

/// Compare independently of the production digit count.
#[cfg_attr(verus_keep_ghost, verus_spec(z => ensures z == (high(a,0) >= high(b,0))))]
const fn at_least(a: [u64; 8], b: [u64; 8]) -> bool {
    let mut i = 8;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant i <= 8, high(a,i as int) == high(b,i as int),
        decreases i,
    ))]
    while i > 0 {
        i -= 1;
        if a[i] != b[i] {
            #[cfg(verus_keep_ghost)]
            proof! { crate::accumulate_math::order(b,a,i as int); }
            return a[i] > b[i];
        }
    }
    true
}

/// Check each power by division, independently of table construction.
#[cfg_attr(verus_keep_ghost, verus_spec(z =>
    ensures z ==> (forall|j:int| 0 <= j < 155 ==> high(#[trigger] p[j],0) == pow(10,j as nat)),
))]
pub(crate) const fn valid_table(p: &[[u64; 8]; 155]) -> bool {
    #[cfg(verus_keep_ghost)]
    proof! { limb_math::bounds(p[0]); vstd::arithmetic::power::lemma_pow0(10); }
    if !matches!(limbs::narrow(p[0]), Some(1)) {
        return false;
    }
    let mut i = 1;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant 1 <= i <= 155, forall|j:int| 0 <= j < i ==> high(#[trigger] p[j],0) == pow(10,j as nat),
        decreases 155-i,
    ))]
    while i < 155 {
        let (q, r) = limbs::divide(p[i], 10);
        if r != 0 || !at_least(q, p[i - 1]) || !at_least(p[i - 1], q) {
            return false;
        }
        #[cfg(verus_keep_ghost)]
        proof! {
            limb_loops::ten((i-1) as nat,i as nat);
            assert(high(p[i-1],0) == pow(10,(i-1) as nat));
        }
        i += 1;
    }
    true
}

/// Test exactly the digit relation required by the model, including zero.
#[cfg_attr(verus_keep_ghost, verus_spec(z =>
    requires forall|j:int| 0 <= j < 155 ==> high(#[trigger] p[j],0) == pow(10,j as nat),
    ensures z == term_math::length(high(a,0), n as int),
        z ==> (forall|d:int| #[trigger] term_math::length(high(a,0),d) ==> d == n),
))]
pub(crate) const fn interval(a: [u64; 8], n: i64, p: &[[u64; 8]; 155]) -> bool {
    if n < 1 || n > 155 {
        return false;
    }
    #[cfg(verus_keep_ghost)]
    proof! {
        limb_math::bounds(a);
        if n == 155 { limb_math::beyond(a,155); }
        vstd::arithmetic::power::lemma_pow0(10);
        vstd::arithmetic::power::lemma_pow_positive(10,(n-1) as nat);
        assert(high(p[n-1],0) == pow(10,(n-1) as nat));
        if n < 155 { assert(high(p[n as int],0) == pow(10,n as nat)); }

        // Every model witness for the same limbs has the accepted length.
        let m = high(a,0);
        if term_math::length(m,n as int) {
            if m > 0 { counted(m,n as int); }
            assert forall|d:int| #[trigger] term_math::length(m,d) implies d == n by {
                if m > 0 { counted(m,d); }
            }
        }
    }
    let d = n as usize;
    (d == 1 || at_least(a, p[d - 1])) && (d == 155 || !at_least(a, p[d]))
}

/// Zero as observed by the model's accessor.
#[cfg_attr(verus_keep_ghost, verus_spec(z => ensures z == (high(a,0) == 0)))]
pub(crate) const fn is_zero(a: [u64; 8]) -> bool {
    #[cfg(verus_keep_ghost)]
    proof! { limb_math::bounds(a); }
    matches!(limbs::narrow(a), Some(0))
}
