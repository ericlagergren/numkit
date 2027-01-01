# Certified decimal arctangent

With `alloc`, [`Context::atan_certified`](../../crates/numkit/src/math/certified_atan.rs)
rounds the principal arctangent in radians. NaNs propagate and signed
zeros pass through destination rounding, including exponent clamping.
All other inputs need finite precision p. Working places grow within
`Context::MAX_PRECISION` and available storage. An exact context or
an unresolved decision at those limits adds only `INSUFFICIENT_STORAGE`
to the existing status and returns a quiet NaN.

## Reduction to a small positive argument

At w decimal places let B = 10^w. Compute the magnitude first. For
u = |x| > 0, use t = u below one and t = 1/u at or above one. In the
latter case the result is π/2 − atan(t). Infinities give ±π/2. All
multiples of π use the [enclosures of Chudnovsky's series](constants.md).

Enclose Bt by integers L and H. For u < 1 use decimal shifts and a
discarded-tail flag. For a reciprocal with adjusted exponent a ≥ w,
0 ≤ Bt ≤ 1. Otherwise 0 ≤ a < w. Keep up to w+1 leading digits of u
as an integer m with r digits. Write u = (m+δ) × 10^(a+1−r) with
0 ≤ δ < 1. Divide 10^(w−a−1+r) by m+1 downwards and by m upwards,
using m on both sides if the tail vanishes. The numerator exponent
lies between 1 and 2w even when the input has many more digits.

Evaluate atan(L/B), then widen its upper bound by H−L decimal units
since the derivative lies between zero and one. If L/B exceeds 1/2,
use π/4 − atan((B−L)/(B+L)). This ratio lies between zero and 1/3.
A negative lower bound after subtraction can be raised to zero since
all the angles so far are nonnegative.

## Splitting wide rational arguments

For v = n/d in (0, 1/2], choose q nearest to d/n. Then
atan(v) = atan(1/q) + atan((qn−d)/(qd+n)). The absolute residual
numerator is at most n/2. The next reciprocal is at least 2q²−q+2,
so only a few steps can fit in the reciprocal kernel's `u32` denominator.
At 4,096 working bits and above, try this decomposition first, then
[short rational splitting](odd-rational-series.md) or
[prefix differences](atan-bit-burst.md). The sequential recurrence
remains available when these reductions decline the input.

Evaluate the reciprocal terms by binary splitting with alternating
signs. For N terms chosen so q^(2N) > D, the tail is smaller than
1/D, and truncating the exact sum adds less than another unit.
A terminal argument below 4/D contributes between zero and 4/D.
Combine these intervals by directed addition or subtraction before
converting to the decimal grid. The exact identity and bounds also
apply when n/d is an endpoint of an interval for the input.

## Series and error

For the resulting argument v in [0, 1/2], choose D = 2^bits where
bits is the bit length of B, so B < D. Use s = floor(vD) and z = s/D.
The unit slope bound costs less than 1/D in this substitution.

Let q = floor(s²/D), a₀ = s and aⱼ₊₁ = floor(aⱼ q / D). The error
Eⱼ = D z^(2j+1) − aⱼ is nonnegative. Multiplying the old error by
z² costs at most Eⱼ/4. Replacing D z² by q adds less than aⱼ/D ≤ 1/2
and rounding the product adds less than one. Starting from zero, the
error stays below two units. Each nonzero aⱼ drops by at least a
factor of four in the next step, so the loop count is bounded by the
bit length of D.

Accumulate floor(aⱼ/(2j+1)) with alternating signs until the first
zero power. The initial term is exact. For j ≥ 1 the division and
power errors sum to less than 1 + 2/(2j+1) < 2 units. The alternating
tail is bounded by its first omitted term, also below two units. For
N included terms the total error including the argument conversion
is at most 2N+3 units of 1/D. Convert the integer sum to units of 1/B
by rounding down, widen both sides by 2N+3 and allow one extra upper
unit for that last floor.

## Tiny inputs

For u > 0 the inward correction u − atan(u) is the integral of
t²/(1+t²) from 0 to u. It lies strictly between 0 and u³/3.
Let a be the adjusted exponent of u, e its stored exponent and
G = 10^(a−p−1). If 3(a+1) ≤ min(e, a−p−1), the correction is less
than both one input quantum and G.

Take floor(u/G). When u is on the grid, decrement this integer.
Otherwise the discarded fraction of u is at least one input quantum,
so the correction cannot cross the grid line below u. In both cases
the true magnitude is strictly in the selected cell. Even after a
decrement across a power of ten, there is an explicit guard digit.
Attach a sticky remainder and apply the sign and destination rules.
An arbitrarily long input tail can invalidate the quantum condition.
Such inputs go through enclosure refinement.

## Decision and checks

Nonzero rational x gives a transcendental arctangent. Otherwise the
exponential of the nonzero algebraic number 2i atan(x) would equal
the algebraic number (1+ix)/(1−ix), contradicting Hermite–Lindemann.
The infinite limits are transcendental too. Thus an accepted endpoint
pair must agree on the rounded representation and all final flags,
including inexactness. All ten rounding modes are monotone, and the
pre-rounding tininess boundary is a single threshold. Double w on a
disagreement. Input storage and exact intermediate products are
additional to the working places.

The [generator](../../tools/certified_atan.py) uses directed MPFR and
libmpdec. The [tests](../../crates/numkit/tests/certified_atan.rs)
cover both sides of the reduction thresholds, positive and negative
limits, midpoint crossings, long prefixes, exact tiny witnesses,
untouched flags on retries and trapped conditions.

## Certified half-turn angles

[`atan_pi_certified` and `atan2_pi_certified`](../../crates/numkit/src/math/certified_atan/polar/turn.rs)
give the principal angles divided by π. Inputs on an axis or a diagonal,
including infinite arguments, give exact multiples of ¼ before final
rounding. Preserve the sign of y even on the negative axis. These
cases also work in an exact context.

For the remaining finite inputs the slope t is rational and nonzero
with |t| ≠ 1. If θ/π were rational, 2cos(2θ) would be an algebraic
integer as a sum of roots of unity. It is also rational because
cos(2θ) = (1−t²)/(1+t²). Only 0, ±1/2 or ±1 could be the cosine.
The half values require irrational slopes of magnitude √3 or 1/√3.
The others require a diagonal or axis. This proves inexactness for
the general branch.

Enclose the angle in radians as below, then divide the unsigned bounds
outward by the opposite endpoints for π. For x positive and an exponent
gap a = adjusted(y)−adjusted(x) satisfying 2a+3 ≤ −w, keep the ratio
on a 10^(a−w) grid. The difference between |t| and atan(|t|) is smaller
than |t|³/3, hence below one such unit. Subtract one from the lower
coefficient before division. Restore the sign and the exponent when
testing the two endpoint projections.

For a gap larger than p+3 in magnitude, the smaller ratio is below
10^(−p−3). When the limiting axis angle is nonzero this places the
answer strictly on a known side within half the smaller adjacent
spacing. For a near-diagonal test use k = p+2 places when available.
If the smaller ratio is at least 1−3·10^−k and strictly below one, the
normalized angle differs from the diagonal by less than 10^−k since
the slope is bounded by 1/π. The exact ordering of the magnitudes
determines the side, even when ¼ or ¾ is a midpoint at p = 1.

The [direct MPFR generator](../../tools/certified_atan_pi.py) checks
all quadrants. The [tests](../../crates/numkit/tests/certified_atan_pi.rs)
cover gaps at the storage limits, 10,000-place diagonal neighbors,
clamped and subnormal projections and exhaustion.

## Polar angles

[`Context::atan2_certified(y, x)`](../../crates/numkit/src/math/certified_atan/polar.rs)
uses the same refinement and failure rules. The sign of y selects the sign of
the angle even on either side of the negative axis. Exact zero outputs start at
exponent zero and respect clamping. All angles are in radians.

| Condition, checked in order | Magnitude |
| --- | --- |
| y = ±0, or finite y with infinite x | 0 for positive sign of x, π for negative sign of x |
| x = ±0, or infinite y with finite x | π/2 |
| Both infinite, or equal nonzero magnitudes | π/4 for x positive, 3π/4 for x negative |

For the remaining finite arguments, let n and d be the smaller and
larger magnitudes. Enclose atan(n/d) by the unit-interval method above.
Subtract it from π/2 if |y| exceeds |x|. If x is negative, subtract
the resulting first-quadrant angle from π. Every nonzero polar angle θ
is transcendental. In the finite case with x nonzero,
exp(2iθ) = (x+iy)/(x−iy), and all nonzero special cases are rational
multiples of π.

The enclosure divides normalized prefixes. Write n = m × 10^a and
d = r × 10^b with m and r in [1,10). The first w+1 significant digits
give outward bounds on Bm and Br by a floor and a possible unit
increment, where B = 10^w. For b−a > w use [0,1] for Bn/d. Otherwise
multiply the numerator bounds by 10^(w+a−b) and divide by opposite
denominator bounds, rounding outwards. This avoids expanding the full
exponent gap or rounding the quotient in the destination context.

### A small first-quadrant angle

For x positive and t = |y/x| very small, the absolute grid may lose
every significant digit. Let h be the adjusted exponent of |y| minus
that of x. Then 10^(h−1) < t < 10^(h+1). Choose g between p and w
such that 3(h+1) ≤ h−g−2, if possible. For G = 10^(h−g−2),
the inward correction t − atan(t) is strictly between zero and G.

Multiply the normalized numerator prefix bounds by 10^(g+2) before
the outward division to get integers L ≤ t/G ≤ H. Consequently

    L−1 < atan(t)/G < H.

The prefix bounds imply L ≥ 10^(g+1). Both extreme open cells, from
L−1 to L and from H−1 to H, therefore have an explicit guard digit even
after decrementing across a power of ten. Round each cell using its
integer part and a sticky remainder. No destination boundary lies in
either cell. Agreement on the representation and conditions covers
every interior value by monotonicity and inexactness. In particular,
when L = H the answer is on the inward side of an exact quotient tie.
If the projections disagree, try the absolute grid and then refine.

The [polar generator](../../tools/certified_atan2.py) uses exact dyadic
second inputs and directed MPFR bounds on the first. The
[angle tests](../../crates/numkit/tests/certified_atan.rs) also check
each single-argument reference with x = 1. Dedicated
[polar cases](../../crates/numkit/tests/certified_atan/polar.rs) cover
the signed axes, both infinite limits, exponent gaps in both directions
and perturbations above and below a tiny quotient tie.

## Inverse sine and cosine

[The principal inverse functions](../../crates/numkit/src/math/certified_atan/arcs.rs)
`asin_certified` and `acos_certified` return radians and share the
arctangent retry rules. Check |x| ≤ 1 on the exact input, including any
digits beyond the working places. For sine, either zero retains its sign and
exponent subject to destination clamping. For cosine, +1 gives +0 starting
at exponent zero. The remaining special angles use π or ±π/2.

For 0 < u = |x| < 1, use positive half-angle tangents

    asin(u) = 2 atan(u / (1 + √(1−u²)))
    acos(u) = 2 atan(√(1−u²) / (1 + u)).

Both arguments lie in [0,1]. The first increases with u and the
second decreases. For each rounded endpoint a/B of u, enclose
B√(1−(a/B)²) by the integer square root of (B−a)(B+a), increasing
its upper bound by one when the square root is inexact. Divide
outwards, reversing the endpoints of any denominator interval.
The denominators on this grid are at least B. Apply the arctangent
enclosure above and double its endpoints. Use odd symmetry for
negative sine inputs and π − acos(u) for negative cosine inputs.
Near +1 the small cosine angle is computed directly. The working places
may have to reach the first non-nine after the decimal point before
the input enclosure can exclude +1.

For u < 1/2 the derivative of asin(u) − u lies between 0 and u².
The outward correction is therefore less than u³, so the same
tiny-input grid test applies. An off-grid input is at least one
input quantum from the next grid line. At a grid point use the
cell immediately above it. Both cases use the floor and a sticky
remainder without a decrement.

Every nonzero result θ is transcendental. Both sine and cosine
of θ are algebraic, so exp(iθ) is algebraic and Hermite–Lindemann
applies. Check inexactness, all other flags and the representation
as for arctangent. The [generator](../../tools/certified_arcs.py)
uses directed MPFR and libmpdec on both sides of decimal rounding
boundaries and near ±1. The [additional checks](../../crates/numkit/tests/certified_atan/arcs.rs)
exercise exact signed zeros, domain failures, long tails, outward
tiny corrections and a retry at 1−10^−300.

## Certified inverse half-turn sine and cosine

[`asin_pi_certified` and `acos_pi_certified`](../../crates/numkit/src/math/certified_atan/arcs/turn.rs)
round principal angles divided by π. Check the full input against [−1,1]
before any truncation.

If the half-turn angle is rational then twice the decimal argument is
a rational algebraic integer by the root-of-unity expressions for sine
and cosine. This leaves exactly five inputs.

| x | asin(x)/π | acos(x)/π |
| --- | --- | --- |
| −1 | −½ | 1 |
| −½ | −1/6 | 2/3 |
| ±0 | signed zero | ½ |
| ½ | 1/6 | 1/3 |
| 1 | ½ | positive zero |

The repeating sixths and thirds use ordinary context division, which
raises `INVALID_OPERATION` in an exact context. Irrational results need
a finite precision and otherwise yield a quiet NaN with
`INSUFFICIENT_STORAGE`.

For general inputs divide the unrounded radian enclosure above by
opposite endpoints for π. Two small-angle branches keep the decimal
exponent separate. Write B = 10^w for the working grid. Integrating
the derivative gives 0 < asin(u)−u < u³ on (0,½).

- At a = adjusted(|x|) with 2a+3 ≤ −w, enclose |x| on a 10^(a−w)
  grid for the sine inverse. One extra upper unit covers the cubic
  correction. For the cosine inverse near zero, the normalized angle
  is within |x| of ½ on the side indicated by the sign of x.
- Near one, form d = 1−|x| exactly, which can require the entire
  coefficient. Put a = floor(adjusted(d)/2). Then D = d·10^(−2a)
  lies in [1,10) for an even exponent and [10,100) for an odd one.
  Enclose 2DB² by integers and take integer square roots, allowing one
  unit for truncation. Since acos(1−d) = 2 asin(√(d/2)), the difference
  from √(2d) lies strictly between zero and d·√(2d)/2. If dB < 1/10,
  the scaled error is below 15dB/2 < 1, so one additional upper unit
  suffices. For the other limits at ±1 the displacement from ½ or 1
  in magnitude is at most √d. A known side inside half the smaller
  adjacent spacing suffices there.

The [MPFR generator](../../tools/certified_arc_pi.py) covers all ten
modes. The [tests](../../crates/numkit/tests/certified_arc_pi.rs) also
exercise 10,000-place endpoint neighbors, exact contexts,
pre-rounding subnormals, input-domain checks and sticky conditions.
