# Arcsine-weighted tanh-sinh integration

[`integrate_arcsine_tanh_sinh`](../../crates/numkit/src/real/taylor/arcsine.rs) encloses

    ∫₀¹ g(x) dμ(x),     dμ(x) = dx / √(x(1−x)).

Supply the bounded integrable factor **g alone** on [0,1]. The two
square-root singularities are built into the weight. Its total mass is
π. Divide the result by an enclosure of π for an arcsine expectation.
The returned model must use each supplied seed and enclose the same
function on the entire seed domain, including endpoint values. The
routine checks seed identity and some necessary consistency conditions.
The caller supplies the mathematical guarantee.

The [scalar tanh-sinh rule](../../docs/math/tanh-sinh.md) in
[PR #514](https://github.com/ericlagergren/numkit/pull/514) samples
an integrand at transformed trapezoid nodes and estimates convergence
from successive approximations. Here the double-exponential transform
places **panel boundaries**. Every panel, including both tails, has an
integral enclosure. There is no omitted tail or sampled error estimate.

For a one-sided factor x^(a/b−1) (−ln x)^m, use the
[power-log routine](POWER-LOG.md) with the same panel refinement.

## Double-exponential coordinates

Use t ≥ 0 on both sides of the midpoint. Set

    u = (π/2) sinh(t),   q = exp(−u),
    w = (1 − tanh u)/2 = q²/(1+q²).

The left coordinate is x = w and the right coordinate is x = 1−w.
Both use the same positive measure dμ(w), with the limits ordered by
increasing w. At t = 0, q = 1 and w = 1/2. At t = ∞ both are zero.
The small coordinate remains available even when 1−w rounds up to 1.
Use directed `sinh_with`, `exp_with` and `atan_with` on decimal
intervals. Obtain π/2 from 2 atan(1).

Each boundary corresponds to **one exact t**. The two children of a
subdivision share the new node and inherit the outer nodes. The exact
w lies in its computed interval. Outward hulls of adjacent panel
domains can overlap. These hulls are used to construct valid models,
while the integrals use differences of primitives at the exact
boundaries. In particular, for three successive nodes A, B, C the sum

    (M(A) − M(B)) + (M(B) − M(C))

encloses M(A) − M(C). The common exact value at B belongs to both
occurrences. Rounding them independently can widen the result. The
partition still represents each interior point once apart from common
endpoints, which have measure zero.

## Weighted moments

For Mₖ(w) = ∫₀ʷ zᵏ dμ(z) the substitution z = sin² θ gives
M₀(w) = 2 atan(q). The derivative of wᵏ⁻¹√(w(1−w)) for k ≥ 1 is

    ((k−1/2) w^(k−1) − k w^k) / √(w(1−w)).

The boundary term vanishes at zero, so

    2k Mₖ = (2k−1) Mₖ₋₁ − 2 w^(k−1) q/(1+q²).

Near zero the subtraction can lose significant digits. Intersect
with 0 ≤ Mₖ ≤ w Mₖ₋₁. Each panel moment is a difference between
primitives at the nearer and farther t nodes, starting at zero on
a tail. Also bound it by the range of wᵏ times the panel mass.

For a [Taylor model](TAYLOR.md) centered at c write h = x−c. If
Zⱼ = ∫ wʲ hᵏ dμ over the panel, the next centered power has moments

    Z′ⱼ = Zⱼ₊₁ − c Zⱼ             on the left,
    Z′ⱼ = (1−c) Zⱼ − Zⱼ₊₁         on the right.

The [moment calculation](../../crates/numkit/src/real/taylor/arcsine/moments.rs) starts with
k = 0. Sum each polynomial coefficient times Z₀ at its own degree,
and add the full signed remainder times the positive panel mass.
Intersect with the local range of g times that mass.

## Refinement and limits

Start with both half-intervals. Choose the splittable panel with
greatest integral width, preferring smaller x on ties. Bisect a finite
parameter interval at a strictly interior rounded mean. Split a tail
at the next integer t through 6. The last tail remains enclosed at
the cutoff. A panel can carry uncertainty even if it cannot be split.

Each child range intersects the parent range. Check ranges at shared
contacts and intersect every ancestor's area with the sum of both
children. The root sum retains the whole integral at every budget.
A detected contradiction gives `RealError::Domain`. An arithmetic
or callback error propagates even if an earlier partition succeeded.

Use Taylor order d from 1 through 8 and precision p from 1 through
128 significant digits. Boundaries, moments and sums use p + 24
digits. Models use p digits. Round the final bounds outward at p,
then test their upward width against the finite, nonnegative target.
Only `ArcsineStop::Target` certifies that width. `Budget` and `Stalled`
also return valid enclosures.

Allow at most 128 splits. After s splits the method has used 2 + 2s
models, s new interior nodes and at most 12 tail splits. Counting
interval operations outside model construction and transcendental
kernels, work is O((s+1)d² + (s+1)²). Storage is O((s+1)(d+1)).
An overly broad seed range or a singularity of g itself may prevent
a callback from producing a model.

## Checks

The [tests](../../crates/numkit/tests/real/arcsine.rs) use Machin's identity with independent
alternating sums for π and the full moments π binomial(2k,k)/4ᵏ.
They also compare 1/(1+x) against π/√2 and exp(−x) against integrated
alternating series bounds. A zero integrand with deliberately loose
endpoint models exercises both t = 6 cutoffs and checks that residual
tail uncertainty survives.

```sh
cargo test --locked --features real,solve --test real arcsine::
```
