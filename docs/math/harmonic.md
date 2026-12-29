# Exact harmonic numbers

[`harmonic(n)`](../../crates/numkit/src/discrete.rs) sums 1/j for
1 ≤ j ≤ n and returns zero for the empty sum. For a nonempty interval
[a, b], a singleton returns 1/a. Otherwise split at m = ⌊(a+b)/2⌋
using `u32::midpoint`. Since a ≤ m < b, the second half [m+1, b] starts
at a representable index even when b is `u32::MAX`.

The tree uses n−1 additions for n > 0 and at most 32 splits along a
path. Each addition can require large products, divisions and greatest
common divisors. The tree keeps one completed sibling per active split.
The bounds below concern individual integer sizes. Callers must allow
for these siblings, arithmetic workspace and allocation overhead.

## Size of intermediate sums

Write L(n) = lcm(1, …, n). Every reduced denominator divides L(n).
[`Rational` addition](../../crates/numkit/src/rational/big.rs) divides
out the common denominator factor before multiplying. Thus even the
unreduced sum uses at most the least common multiple of the two
denominators. All terms are positive, so the scaled numerators and
their sum are at most Hₙ L(n). Grouping indices (2ʲ, 2ʲ⁺¹] shows
Hₙ ≤ 1 + ⌈log₂ n⌉ ≤ 33. Reduction and Euclidean remainders only
decrease the magnitudes.

For h = ⌈n/2⌉ we have L(n) dividing L(h) C(n, n−h). A prime power
in (h, n] contributes a factor of its prime to that binomial by
Legendre's formula. All its smaller powers are at most h. Using
C(n, n−h) ≤ 2ⁿ for even n and ≤ 2ⁿ⁻¹ for odd n (two equal central
terms), induction from L(1) = 1 gives L(n) ≤ 2²ⁿ.

The [integration test](../../crates/numkit/tests/discrete.rs) checks
H₁₀₀₀₁ by summing integers over 10,001! and reducing just once. The
internal test sums short intervals ending at `u32::MAX` in reverse
order and compares with the balanced tree.

## Storage and shifts on 32-bit targets

The following details depend on `num-bigint` 0.5.1, in particular
`src/biguint/division.rs`. On 32-bit targets its large magnitudes use
a vector of at most 2²⁹−1 unsigned 32-bit limbs. On 64-bit targets
both the bit counts and the limb counts fit in `usize` directly.

For the 32-bit division bound, save a few bits in the estimate for L.
Induction using the ratio of successive central coefficients gives
C(2k,k) ≤ 4ᵏ/√(k+1). For odd rows use C(2k+1,k) = C(2k+2,k+1)/2.
For n ≥ 2³¹ the first eight applications of the L recurrence all
have an index j ≥ 2²⁴. Each central coefficient is then ≤ 2ʲ⁻¹¹,
saving at least ten bits per step after allowing for odd j. Hence
L(n) ≤ 2^(2n−80). Even after six bits for Hₙ and up to 31 bits for
initial division normalization, a dividend occupies at most 2³³−45
bits, or fewer than 2²⁸ limbs. For smaller n the original 2²ⁿ bound
already suffices.

The [Lehmer gcd](../../crates/numkit/src/rational/lehmer.rs) works on
64-bit word pairs and takes remainders of the same bounded operands.
Packing or unpacking the last partial word can add one 32-bit limb.
The [wide arithmetic](../../crates/numkit/src/coeff/wide.rs) paths
limit transforms to 2²⁶ input words. Workspace lengths fit in `usize`
even at 23 times this length plus seven words for reciprocal division.
Oversized or unavailable workspaces fall back to `BigUint`.

In `div_rem_burnikel_ziegler` the initial power-of-two level is at
most B = 2²⁷ limbs. It can double to 2B if the divisor exceeds B
limbs or the high dividend block is at least the divisor. The latter
test cannot double the level again after the first condition holds
because then the high block is zero. Extra normalization uses a
`u64` shift and pads the divisor to the level. A recursive divisor
has at least 65 limbs, so even a shift to 2B limbs leaves the shifted
dividend plus a guard limb below 4B limbs. Splitting the normalized
dividend halves the level. Products and concatenations in the
recursive steps use at most two such half-blocks plus guard limbs.

One correction in `div_three_halves_by_two` computes a bit shift as
the half-level times 32 in `usize`. Only the top half-level B would
overflow. This correction requires the leading dividend block to be
at least the leading divisor block. Put β = 2^(32B).

- If the divisor had at most B limbs, padding to 2B makes its low
  half zero. The incoming remainder is strictly smaller than the
  divisor in **both** half steps. Its leading block must therefore
  be smaller too.
- If the divisor had more than B limbs, it is at least β. The whole
  quotient is less than β/2 by the dividend bound, which normalization
  preserves as a ratio. A correction would start a quotient block at
  β−1 and decrement at most twice, giving at least β−3. Neither block
  of this quotient can be that large.

All deeper half-levels are at most B/2 and their shifts fit.
