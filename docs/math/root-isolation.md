# Certifying simple real roots

[`Polynomial<Decimal>::isolate_roots`](../../crates/numkit/src/roots/isolate.rs)
searches a closed domain in breadth-first order. A simple bracket contains
exactly one root, of multiplicity one. Use `Polynomial::root` to refine it.
Only `Complete` proves that the simple list accounts for every root.
A nonzero constant is complete with no roots. Zero gives `Everywhere`.

## Choosing the test

[Wilkinson's polynomial](../../crates/numkit/examples/wilkinson.rs) has
twenty simple integer roots. Subtracting exactly 2⁻²³ from its coefficient
of x¹⁹ leaves ten real roots. On [0, 21] the interval Horner enclosure loses
the dependence between repeated occurrences of x. Most subintervals still
contain zero in both the value and derivative enclosures after many splits.

| Certificate | What it proves | Cost and tradeoff |
| --- | --- | --- |
| Interval Horner | Exclusion, or uniqueness by strict monotonicity and endpoint signs | Linear work in degree per region. Wide bounds can force many splits. |
| Signed subresultant Sturm sequence | Exact distinct count from endpoint variations on a square-free polynomial | Reuse each midpoint count. A dense chain can store Θ(n²) integers and evaluating it takes O(n²) arithmetic operations per new point. |
| Bernstein or Descartes | Zero or one interior root from zero or one variation | O(n) integers per pending region. O(n²) additions per bisection, plus shifts. Higher variations are inconclusive. |
| Descartes with a Sturm fallback | Resolve ambiguous variation counts, including empty intervals near complex roots | Requires a second exact representation and a multiplicity test. An eager fallback would build a chain even when subdivision rapidly separates the roots. |

The implementation uses the [Descartes test](../../crates/numkit/src/roots/isolate/descartes.rs)
with interval Horner outside a bounded workspace. It needs neither polynomial
division nor square-free preprocessing. The coefficient signs are exactly
those of the Bernstein coefficients on the same interval, since the
corresponding multipliers are positive binomial coefficients.

For comparison, the example removes repeated factors, then takes negative
remainders over the rationals. The library's [Brown recurrence](../../crates/numkit/src/polynomial/rational/subresultant.rs)
would need sign corrections for Sturm counting. If Rᵢ₊₁ = lc(Rᵢ)^(g+1)
rem(Rᵢ₋₁,Rᵢ)/β with degree gap g, use signs s₀ = s₁ = 1 and
sᵢ₊₁ = −sᵢ₋₁ sign(lc(Rᵢ)^(g+1)/β). This follows by scaling the dividend
in ordinary division. Making every leading coefficient positive can reverse
Sturm signs. Even a correct chain for p/gcd(p,p′) counts a repeated root
once. Reporting a simple root would additionally require excluding roots
of gcd(p,p′) in its bracket.

## Correctness

Let p have degree n ≥ 1. For a < b the stored ascending coefficients
represent a positive multiple of

    Q(t) = (1+t)ⁿ p((a+bt)/(1+t)).

Write a = 10ᵉ A and b = 10ᵉ B, choosing the minimum decimal exponent
among nonzero endpoints. The exponent of the term of degree i becomes
eᵢ + i e.
Subtract their minimum k over nonzero terms to make P(y) = 10⁻ᵏ p(10ᵉ y)
integral. Zero terms impose no scale constraint. The first Taylor shift
and multiplication by powers of A−B give P(B+(A−B)t). Reversing all n+1
coefficients sends R(t) to tⁿ R(1/t). Shifting by one now gives
(1+t)ⁿ P(B+(A−B)/(1+t)), as required.

At the exact midpoint, the right child is Q(1+2t) and the left is
(2+t)ⁿ Q(t/(2+t)). Substitution gives the same definition of Q on
each half up to a factor 2ⁿ. Reversing before and after the right
substitution implements the left one. Both retain all n+1 slots.

Each factor x−r of p contributes (a−r)+(b−r)t to Q. Thus positive
roots correspond bijectively to roots in (a,b), preserving multiplicity.
The zero runs at the low and high ends give the multiplicities of a and
b respectively. The search reports a run of one as a singleton and
deduplicates shared endpoints. A longer run requires continued coverage.

By [Descartes' rule of signs](https://mathworld.wolfram.com/DescartesSignRule.html),
ignoring zero coefficients gives V = M + 2j for j ≥ 0 and interior
multiplicity M. Hence V = 0 excludes interior roots and V = 1 proves
one simple root. An interior bracket also requires both endpoints to be
nonroots. In particular, an odd multiple root can change sign but cannot
pass this test. An endpoint singleton can also belong to an unresolved
region.

The fallback encloses p and p′ by the simultaneous Horner recurrence.
If p excludes zero, discard the region. If p′ excludes zero, strict
monotonicity and exact endpoint signs settle existence and uniqueness.
On a singleton the two exact evaluations distinguish a multiple root
(`Multiple`) from a simple root or a nonroot.

Every split replaces a region by two closed halves with the same union.
The tests only remove regions whose roots are all accounted for.
Induction therefore gives coverage by the simple, pending and unresolved
lists. Interior brackets from separate branches have disjoint interiors.
No bracket includes a second endpoint root. At exhaustion the search
still tests queued nodes and retains undecided leaves under `Limit`.
Repeated roots on a nonsingleton domain can use the full budget. No
multiplicity is inferred from the number of unresolved intervals.

The [Lean model](../../proofs/Isolation.lean) checks the Taylor passes,
the two homogeneous substitutions, the decisions given Descartes' rule
and the search budget invariant. The rule itself, the link to the Rust
loops and the exact arithmetic implementations require separate review.

## Resource bounds

After s splits, tested plus pending equals 1 + 2s. At most s + 1
regions are pending. The caller limits s and no array is preallocated
from the limit. Traversal uses a queue with no recursion.

The degree cap of 64 bounds quadratic shifts. Before expanding powers
of ten, let D bound digits of the scaled coefficients and W those of
A and B. Each term (A+Bt)ⁱ (1+t)ⁿ⁻ⁱ has absolute coefficient sum at
most 2ⁿ 10^(nW). There are n+1 ≤ 2ⁿ terms, so 4(D+nW)+2n bits suffice
per stored coefficient. Each subsequent translation has n passes that
at most double the largest magnitude, and scaling by powers of two adds
at most n bits. If either bound exceeds 16,384 bits the subtree uses
Horner. This limits a transform to 65 integers with at most 130 KiB
of magnitude data in total, excluding allocator overhead.
The shift caps control the new representation. The original decimal
operands, exact midpoints, fallback arithmetic and output still depend
on input sizes and the split budget.

## Results on [0, 21]

The [original search](https://github.com/ericlagergren/numkit/pull/576)
and the hybrid ran with the same budgets. Each pair below gives simple
roots and unresolved regions. Only the two rows with zero unresolved
regions for the hybrid certify complete counts.

| Input | Budget | Horner at `7a38011c` | Hybrid | Hybrid splits |
| --- | ---: | ---: | ---: | ---: |
| Wilkinson | 20,000 | 1 / 19,709 | 20 / 0 | 19 |
| Perturbed | 20,000 | 1 / 19,709 | 10 / 0 | 11 |
| Wilkinson squared | 128 | 0 / 127 | 0 / 20 | 128 |

## Reproduction

Run `cargo test --locked --features alloc --test isolation --example wilkinson`
to compare the rank of every bracket with independent exact Sturm counts.
Run `cargo bench --locked --features alloc --bench isolation` for the
[benchmark](../../crates/numkit/benches/isolation.rs). The [native driver](../../tools/kernels/README.md#application-workloads)
uses the same source on both revisions with a shorter budget.
