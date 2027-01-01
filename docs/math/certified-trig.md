# Certified decimal sine, cosine and tangent

With `alloc`, the [certified radian functions](../../crates/numkit/src/math/trig/certified.rs)
round to the destination context in all ten modes.

| Call on a Context | Result |
| --- | --- |
| `sin_certified(x)` | sine |
| `cos_certified(x)` | cosine |
| `tan_certified(x)` | tangent |
| `sin_cos_certified(x)` | (sine, cosine) from a shared reduction |

Either signed zero gives the signed input for sine and tangent, and
positive one for cosine, with destination clamping. NaNs propagate and
infinities signal invalid operation.

Other arguments need finite precision p. Working places grow within
`Context::MAX_PRECISION` and available storage. For an argument with k
integer digits, full phase reduction can require about k+p digits of π.
An exact context, refused storage or an unresolved decision gives a quiet
NaN with only `INSUFFICIENT_STORAGE`. Single calls require agreement only
for the requested component.
A pair returns both results and their combined flags, or two NaNs on
failure. For example, just below π/2, nearest rounding can already
prove sine rounds to one while cosine still needs many more places.

## Phase enclosure

Use B = 10^w. Compute with the magnitude u before restoring the
sign by symmetry. For u < 1, truncate Bu to an integer with error
less than one. Otherwise discard input digits past w places and
apply the existing [phase reduction](../../crates/numkit/src/math/phase.rs).
It uses either a [reciprocal window](../../crates/numkit/src/math/window.rs)
or a full Chudnovsky reduction. Both require agreement on the floor
of 2Bu/π for the retained input, up to whole turns. An ambiguous
quotient calls for refinement.

Write this floor as qB + b where |b| ≤ B/2, keeping q modulo four.
The floor and the discarded input fraction together cost less than
two quarter-turn units since 2/π < 1. If L and H enclose Bπ/2 by
[Chudnovsky's series](constants.md), take the reduced angle with sign b
and magnitude floor(|b|L/B) in units of 1/B. Its magnitude is less
than one radian. An absolute error allowance of H−L+5 units covers
the constant width, conversion from quarter-turns by π/2 < 2, and
a final unit for integer division. Both components have unit slope
bounds on the whole real line. The enclosure remains valid even if
the true angle is on the other side of a quadrant boundary.

The working places bound the series grid. Input storage, integer
products and reduction scratch are additional. After truncation an
argument with k integer digits retains at most k+w digits. The full
reduction needs fewer than 3.33(k+w) + 64 reciprocal bits. Before any
expansion of the decimal exponent, ask the allocator for k + p digits.

## Series

For small working widths, take D = 2^bits with bits the bit length
of B. The substitution z = floor(Da/B)/D costs less than 1/D.
Let Q = floor(Dz²). Start T at Dz for sine and D for cosine. For
a term of degree n use the recurrence

    T' = floor(T Q / (D (n+1)(n+2))).

Each term shrinks by at least a factor of two. The difference from
the corresponding true scaled Taylor term at z satisfies
E′ ≤ (E + 1)/2 + 1. Indeed T ≤ D, so replacing Dz² by Q adds at most
one unit before dividing by (n+1)(n+2) ≥ 2. The final floor adds less
than another unit. Starting at zero, E stays below three. Accumulate
with alternating signs until the first zero term. At that point the
alternating tail is also below three units. For N included terms,
widen the converted decimal sum by 3N+5 units of 1/B. This includes
the input substitution and the conversion back by flooring. Add the
phase allowance above, restore the quadrant and apply the input sign.

## Decimal bit burst

At 1,024 or more working places, split the reduced magnitude into exact
decimal chunks ending at positions 2, 4, 8, and so on. Trim trailing zeros
before splitting and skip empty chunks. The sum of the chunks is exactly
a/B. After a prefix of h places, a subsequent chunk x = c·10^−e
satisfies 0 ≤ x < 10^−h and e ≤ 2h. This shrinkage compensates for the
size of the coefficients.

For each chunk, use one binary split of the Taylor series of exp(ix).
For a block of n consecutive terms following factorial index a, let
P = c^n and Q = (a+1)···(a+n). The ratio of the final term to the term
at a is i^n P / (Q·10^(en)). The sum of the block relative to that
term has the same denominator and a numerator T. A single leaf has
T = ic. For a split into lengths l and r, join by

    T = T_left Q_right 10^(er) + i^l P_left T_right.

Multiply the P and Q factors separately. The real part of each block's
sum is nonpositive and its imaginary part is nonnegative. In each
subsequence the terms alternate with decreasing magnitude, starting
with a negative real term and a positive imaginary term. This orders
the magnitude subtractions after rotating the right block. The same
argument bounds each partial sum in magnitude by its first term.

If x < 10^−g, the magnitude of the n-th term is at most
10^−(ng + Σ_j max(0,n+1−10^j)), where the sum is over j ≥ 1. Every
integer k from 1 through n contributes floor(log₁₀(k)) to the bound
on log₁₀(n!). Find the smallest n where this exponent reaches w.
Both alternating tails cost at most one working unit. The floor of
the sine numerator and the floor of the cosine correction cost less
than another unit each. For the correction, subtract that floor from B
to obtain the approximate cosine. Discarding decimal places before
the integer division by Q gives the same floor as doing both
divisions at once.

Reconstruct the joint result with the sine and cosine angle addition
identities. Every exact and approximated component lies in [0, 1].
For two component estimates with errors at most E/B and 2/B,
their product has error at most (E+2)/B by expanding the difference
one argument at a time. Write the next cosine as 1−δ and use the correction terms for
both components. In later windows this replaces a product close
to full working width with a product by a short coefficient for δ.
Compute the integer products exactly and round each correction once
toward zero. Clip the estimates to [0, 1],
which cannot increase the error. The new radius in working units is
2E+5. The first nonzero chunk starts at radius 2. For m nonzero chunks,
the resulting radius is 7·2^(m−1)−5. Since there are at most
1+ceil(log₂(w)) windows, this radius grows at most linearly in w.
Widen both components by this radius and the phase allowance.
The pair and tangent reuse the resulting unrounded enclosures.

The first window uses at most w+9 terms and e ≤ 2. When the previous
window ends at h ≥ 2, n ≤ ceil(w/h) and e·n ≤ 4w. For either case,
Q has at most n times the digit count of n. A checked workspace
estimate covers these products and the decimal alignment. If the
estimate cannot be satisfied, use the original recurrence.
[Solver checks](../../proofs/trig_burst.py) cover the split identities,
nonnegative partial sums by induction, and the reconstruction error.

## Projection

For any nonzero decimal x both components are transcendental. If
either were algebraic, the other would be algebraic by the circle
identity and so would exp(ix), contradicting Hermite–Lindemann.
Require a determined sign and agreement on the full representation
and all flags, including inexactness, at the two endpoints. Each
rounding mode is monotone and tininess before rounding has a single
threshold. These checks therefore cover every possible true value.
Start at p+16 places and double, retaining components already decided.
Transcendence keeps the value off every rounding boundary. A narrow enough
enclosure decides the result if the required workspace is available.
Failed projections leave no flags in the caller.

## Tiny displacements

For 0 < u < 1, both u − sin(u) and 1 − cos(u) are positive and
strictly below u³ and u² respectively. Use u and one as the respective
anchors. With adjusted exponent h of the anchor, set G = 10^(h−p−1).
If the displacement is smaller than both G and one stored input
quantum of the anchor, the true magnitude is strictly in the open grid
cell just below the anchor. At a grid point decrement the integer
part of anchor/G. Otherwise its discarded fraction is at least one
input quantum, so the original floor suffices. Even across a power
of ten an explicit guard digit remains. A sticky remainder then gives
the exact projected representation and flags. Long tails that may
cross a boundary go through full refinement.

## Tangent

For nonzero decimal x the tangent is finite and transcendental.
The poles are odd multiples of π/2, and an algebraic value t = tan(x)
would make exp(2ix) = (1+it)/(1−it) algebraic. Require the unrounded
sine and cosine enclosures to be strictly on one side of zero. If a
sign is unresolved, refine. This keeps division by zero out of the
caller's status.

Let [s₀,s₁] and [c₀,c₁] be integer bounds on B times the respective
magnitudes. Enclose B |tan(x)| by

    floor(B s₀ / c₁) ≤ B |tan(x)| ≤ ceil(B s₁ / c₀).

Apply the quotient sign and check endpoint projections directly.
The individual components need no destination rounding. Near π/2
a sine close to one may still straddle a rounding boundary even
after the cosine sign and tangent rounding have been determined.

For the tiny case, the grid test 3(h+1) ≤ min(e, h−p−1), with
h = adjusted exponent of u and e its stored exponent, implies
0 < u < 1/2. On [0,u], cos(t) ≥ 1−t²/2 ≥ 7/8, so tan(t) ≤ 8t/7.
The correction tan(u) − u is the integral of tan²(t) over this
interval and lies strictly between 0 and u³. The test makes this
outward displacement smaller than both G and one input quantum.
The true value stays below the next grid line. Keep the floor of
u/G even for an exact grid point and append a sticky remainder.

## Reproduction

The [generator](../../tools/certified_trig.py) encloses both components
using directed MPFR at both ends of the decimal input interval, checking
monotonicity there. It requires agreement after libmpdec rounding.
The [tests](../../crates/numkit/tests/certified_trig.rs) exercise
quadrant boundaries, near ties, subnormal status, the packed window
cutoff and adjusted exponents on both sides of it. The
[tangent generator](../../tools/certified_tangent.py) also verifies
a constant cosine sign across the input enclosure. The
[tangent tests](../../crates/numkit/tests/certified_trig/tangent.rs)
cover overflow and underflow, arguments on either side of a pole,
and outward corrections crossing a tiny midpoint.

```sh
python3 -B tools/certified_trig.py | cmp - crates/numkit/tests/certified_trig.txt
python3 -B tools/certified_tangent.py | cmp - crates/numkit/tests/certified_tangent.txt
cargo test --locked -p numkit --features alloc --test certified_trig
```

## Certified multiples of π

[`sin_pi_certified`, `cos_pi_certified` and `tan_pi_certified`](../../crates/numkit/src/math/trig/certified/turn.rs)
use the same destination projection and refinement. Exact axes and
tangent at odd quarter-integers need none and also work in an exact
context.

| x | sin(πx) | cos(πx) | tan(πx) |
| --- | --- | --- | --- |
| Integer | Zero with sign of x | (−1)^x | Signed zero |
| Odd half-integer | ±1 | Positive zero | Signed infinity and `DIVISION_BY_ZERO` |
| Odd quarter-integer | Irrational | Irrational | ±1 |

The tangent signs at zeros and poles follow x with reversal for an odd
integer part of |x|, matching `tan_pi`. The remaining projections must
be inexact. For rational x, twice the sine and twice the cosine are
algebraic integers by the root-of-unity expressions. If rational they
are integers, leaving only 0, ±1 or ±1/2 for each component. The last
possibility requires a factor of three in the reduced denominator of x,
which excludes finite decimals. Rational tangent implies rational
cos(2πx) by the double-angle identity, leaving only the cases above.

Extract the integer parity and fractional digits of |x| exactly.
Measure the signed offset d from its nearest half-integer before
multiplication by π. This reduction uses the input coefficient, with no
expansion of a positive exponent. On the B = 10^w grid, truncating |d| costs
less than π units in radians. With L ≤ Bπ ≤ H, the product division costs less
than one more unit. H−L+5 therefore covers the entire phase error for
the reused series on |πd| ≤ π/4.

For a = adjusted(|d|) with 2a+6 ≤ −w, put t = π|d|. Here t² < 10^(−w−2)
and t·10^−a < 40. Bound this normalized angle directly by multiplying
outward endpoints. The inequalities t−t³ < sin(t) < t and
t < tan(t) < t+t³ cost less than one unit on this grid. For tangent
near a pole, take the directed reciprocal before restoring the exponent.
The cosine of t lies strictly below one by less than t², so a tiny
decrement suffices to determine the value and conditions.

Near an odd quarter-integer with distance less than 10^(−p−2), the
tangent slope in x is bounded by 4π < 16. Its magnitude therefore lies
strictly on the known side of one inside half the smaller adjacent
spacing, even at p = 1.

[Directed MPFR cases](../../tools/certified_turn.py) exercise all ten
rounding modes. The [tests](../../crates/numkit/tests/certified_trig/turn.rs)
also probe shifts of 10^−10000 on either side of axes, the minimum
stored exponent, pole signs, clamps and exact contexts.

## Certified normalized sinc

[`sinc_pi_certified`](../../crates/numkit/src/math/trig/certified/turn/sinc.rs)
rounds sin(πx)/(πx) with the same refinement as the half-turn
functions. Both signed zeros give one. Other integers give positive
zero. For a nonintegral decimal argument the sine is a nonzero
algebraic number and πx is transcendental, so an exact endpoint
projection cannot certify the quotient.

By evenness work on |x|. Enclose the unrounded sine as above and
enclose π times the normalized magnitude of x separately. At a
half-integer the numerator is exactly ±1. For a tiny distance about
an integer scale the numerator relative to that distance. Divide
magnitudes with opposite endpoints, then restore the difference of the
two decimal exponents when checking for agreement.

For 0 < |d| ≤ 1/4, the alternating sine series gives

```text
d² < (πd)²(1/6 − (πd)²/120) < 1 − sinc(d) < (πd)²/6 < 2d².
```

This determines the side of one for tiny x. It also gives a useful
test near a nonzero integer. Write |x| = k+d, k ≥ 1, and r = |d|/k.
The magnitude relative to r is sinc(d)/(1+d/k). It is below one when
d > 0 or k|d| ≥ 1, and above one when d < 0 and k|d| < 1/10.

Use this test only for |d| < 10^(−p−6) with a proved comparison and
r exactly represented at p+2 digits. The relative
displacement is below 2(|d|/k + 2d²) < 3·10^(−p−6). The exact ratio
and local p-digit boundaries, including midpoints, all lie on the
10^(adjusted(r)−p−1) grid. Thus a small perturbation on the proved side
gives the same result and conditions. Inconclusive comparisons and
nonterminating ratios use the general directed quotient.

The [MPFR generator](../../tools/certified_sinc.py) uses exact dyadic
arguments. The [tests](../../crates/numkit/tests/certified_trig/sinc.rs)
also check signed integer neighbors, midpoint and subnormal decisions,
and cases where the quadratic correction decides the side of r.
