//! Connect decoded division to the common rounding relation.
use vstd::{
    arithmetic::power::{lemma_pow_increases, pow},
    prelude::{
        SpecAdd, SpecBitOr, SpecEuclideanMod, SpecEuclideanOrRealDiv, SpecMul, SpecNeg, SpecOrd,
        SpecShl, SpecSub, int, nat, verus,
    },
};

use crate::{
    Kind, Rounding, Status, Value,
    bounded::compact::{POW10, compact_digits},
    divide::quotient,
    encoding::Decoded,
    limb_loops::{self, two},
    limb_rounding::{Seen, input, outcome},
    newton, quotient_math, short_division,
    term_math::{self, mag},
};

verus! {
    // Compute the two bounds for every possible nonzero u128 bit length.
    spec fn buckets(n:nat) -> bool decreases n {
        let k = (n as int*1233)/4096;
        n == 0 || ((k == 0 || pow(10,(k-1) as nat) <= two(n-1)) &&
            two(n as int) <= pow(10,(k+1) as nat) && buckets((n-1) as nat))
    }

    proof fn bucket(m:nat,n:nat)
        requires buckets(m), 1 <= n <= m,
        ensures buckets(n),
        decreases m,
    { if n < m { bucket((m-1) as nat,n); } }

    pub(super) proof fn estimate(x:u128)
        requires 0 < x,
        ensures ({
            let n = 128-vstd::std_specs::bits::u128_leading_zeros(x);
            let k = n*1233/4096;
            1 <= n <= 128 && (k == 0 || pow(10,(k-1) as nat) <= x) && x < pow(10,(k+1) as nat)
        }),
    {
        limb_loops::leading_pair(x);
        reveal(pow);
        assert(buckets(128)) by(compute_only);
        bucket(128,(128-vstd::std_specs::bits::u128_leading_zeros(x)) as nat);
    }

    // Raising the low bit cannot carry a positive input over a power of ten.
    pub(super) proof fn restore(x:u128,y:u128,d:usize)
        requires y == (x | 1), 1 <= d <= 39,
            pow(10,(d-1) as nat) <= y < pow(10,d as nat),
        ensures term_math::length(x as int,d as int),
            0 < x < newton::limit() ==> short_division::operand(x,d),
    {
        assert(x <= y && y as int <= x as int+1 && y % 2 == 1) by(bit_vector)
            requires y == (x | 1);
        if d > 1 {
            limb_loops::ten((d-2) as nat,(d-1) as nat);
            assert(pow(10,(d-1) as nat)%2 == 0);
            assert(y > pow(10,(d-1) as nat));
        } else {
            vstd::arithmetic::power::lemma_pow0(10);
        }
        if d > 34 {
            newton::powers();
            lemma_pow_increases(10,34,(d-1) as nat);
        }
    }

    // Etiny, Etop and Emin of decimal128, as in its layout.
    pub(super) open spec fn bottom() -> int { -6176 }
    pub(super) open spec fn top() -> int { 6111 }
    pub(super) open spec fn least() -> int { -6143 }

    pub(super) open spec fn valid(x:Decoded) -> bool {
        bottom() <= x.exp <= top() && x.coeff < newton::limit()
    }

    pub(super) open spec fn finite(a:Decoded,b:Decoded) -> bool {
        a.kind == Kind::Finite && b.kind == Kind::Finite && b.coeff > 0
    }

    pub(super) open spec fn regular(a:Decoded,b:Decoded) -> bool {
        finite(a,b) && a.coeff > 0
    }

    // A zero keeps its exponent and raises nothing, or defers.
    pub(super) open spec fn zero(neg:bool,e:int,z:Option<(Decoded,Status)>) -> bool {
        z.is_some() == (bottom() <= e <= top()) && (z.is_some() ==> {
            let (w,s) = z.unwrap();
            w.kind == Kind::Finite && w.neg == neg && w.coeff == 0 && w.exp == e && s.0 == 0
        })
    }

    pub(super) open spec fn direct(a:Decoded,b:Decoded,r:Rounding,
                                   z:Option<(Decoded,Status)>) -> bool {
        exists |t:(u128,u128,usize)| #[trigger] newton::path(a,b,r,z,t)
    }

    pub(super) open spec fn selected(a:Decoded,b:Decoded,r:Rounding,
                                     z:Option<(Decoded,Status)>) -> bool {
        if regular(a,b) { direct(a,b,r,z) }
        else if finite(a,b) { zero(a.neg != b.neg,a.exp-b.exp,z) }
        else { z.is_none() }
    }

    // The result is the final rounding of v to decimal128, with all flags.
    pub(super) open spec fn rounds(v:Value,r:Rounding,z:(Decoded,Status)) -> bool {
        let (w,s) = z;
        let x = Seen { neg:w.neg, infinite:false, coeff:w.coeff as int, e:w.exp as int };
        w.kind == Kind::Finite && outcome(34,6144,v.neg,mag(v),v.e as int,v.tail,r,x,s.0)
    }

    // The results that do not defer. An exact quotient of at most 34 digits
    // keeps its exponent, which is at least Emin. Any other leaves room for
    // a carry at Etop.
    pub(super) open spec fn common(v:Value) -> bool {
        let extra = v.m.digits-34;
        if extra > 0 { bottom() <= v.e+extra < top() } else { least() <= v.e <= top() }
    }

    pub(super) open spec fn witness(a:Decoded,b:Decoded,r:Rounding,
                                   z:Option<(Decoded,Status)>,v:Value) -> bool {
        quotient_math::quotient(a,b,v) && term_math::guarded(v,34) &&
        input(34,6144,mag(v),v.e as int,v.tail) &&
        z.is_some() == common(v) && (z.is_some() ==> rounds(v,r,z.unwrap()))
    }
}

verus! {
    // Ten divided by two uses different digit counts and neither the
    // equal-coefficient nor the full-width shortcut. Check all returned fields.
    fn short_example(narrow:bool) {
        let a = Decoded::finite(false,10,0);
        let b = Decoded::finite(false,2,0);
        let da = compact_digits(a.coeff);
        let db = compact_digits(b.coeff);
        proof {
            vstd::arithmetic::power::lemma_pow1(10);
            if da > 2 { lemma_pow_increases(10,2,(da-1) as nat); }
            if db > 1 { lemma_pow_increases(10,1,(db-1) as nat); }
            reveal(pow);
            assert(pow(10,2) == 100) by(compute_only);
            assert(da == 2 && db == 1);
        }
        let z = quotient(a,b,Rounding::HalfEven,narrow,&POW10);
        proof {
            assert(regular(a,b));
            let t = choose |t:(u128,u128,usize)| newton::path(a,b,Rounding::HalfEven,z,t);
            let (q,rem,k) = t;
            assert(rem == 0 && q == 5*pow(10,k as nat));
            let (x,j) = choose |x:int,j:nat| #[trigger] crate::preferred::trimmed(q,k,x,j)
                && crate::preferred::outcome(false,0,x,j,z);
            // Trimming must remove all extra places, since five has no trailing zero.
            let p = pow(10,(k-j) as nat);
            vstd::arithmetic::power::lemma_pow_adds(10,j,(k-j) as nat);
            vstd::arithmetic::power::lemma_pow_positive(10,(k-j) as nat);
            assert(x == 5*pow(10,j)) by(nonlinear_arith)
                requires p > 0, x*p == 5*pow(10,k as nat), pow(10,k as nat) == pow(10,j)*p;
            if j > 0 {
                limb_loops::ten((j-1) as nat,j);
                assert(x%10 == 0);
            }
            vstd::arithmetic::power::lemma_pow0(10);
            assert(z.is_some());
            let (w,s) = z.unwrap();
            assert(w.kind == Kind::Finite && !w.neg && w.coeff == 5 && w.exp == 0 && s.0 == 0);
        }
    }

    // Execute the production dispatch. A second quotient supplies a
    // mathematical witness, only in this harness.
    pub(super) fn complete(a:Decoded,b:Decoded,r:Rounding,narrow:bool)
        -> (out:Option<(Decoded,Status)>)
        requires valid(a), valid(b),
        ensures
            if regular(a,b) { exists |v:Value| #[trigger] witness(a,b,r,out,v) }
            else if finite(a,b) { zero(a.neg != b.neg,a.exp-b.exp,out) }
            else { out.is_none() },
    {
        let out = quotient(a,b,r,narrow,&POW10);
        if matches!(a.kind,Kind::Finite) && matches!(b.kind,Kind::Finite)
            && a.coeff != 0 && b.coeff != 0 {
            let v = Value::quotient(a,b,34);
            proof {
                let t = choose |t:(u128,u128,usize)| newton::path(a,b,r,out,t);
                newton::agree(a,b,t,r,v,out);
            }
        }
        out
    }
}
