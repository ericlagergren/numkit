# Special functions near the smallest binary exponent

The [standalone adapter](standalone-origin.inc) handles finite nonzero
arguments with binary exponent e below −143067 for Ai, Ei, Y₀ and Y₁,
including the order identity Y₋₁ = −Y₁. Negative inputs to Y remain
invalid. Other orders keep the existing conversion path.

## Keeping the scale outside Decimal

For Ei and Y write |y| = m 2ᵉ with 1/2 ≤ m < 1. At p working decimal digits choose
D = 4p, t = m 2^(−D) and d = −e−D, so |y| = t 2^(−d). Here
33 ≤ p ≤ 256 and 1 ≤ d < 2⁶² because the adapter uses the signed
half-range for e. The exponent is checked before negation. Both
t and t/2 must transfer exactly within the ordinary dyadic limits.
All operands use the original significand.

At t and t/2 the existing directed [Ei](../../../crates/numkit/src/math/exp_integral.rs)
and [Y](../../../crates/numkit/src/math/neumann.rs) series evaluate
negative values. Both methods enclose their series and require
agreement on the result and inexactness. Accept only negative normal
returns with exactly `ROUNDED | INEXACT`. Reject any failed or
uncertain call. Negation reverses the endpoint directions, so a
ceiling gives the lower bound on magnitude.

## Airy Ai at zero

For either sign use the directed [Ai kernel](../../../crates/numkit/src/math/airy.rs)
at zero. Both endpoint calls must return positive normal values with
exactly `ROUNDED | INEXACT`. The value and first derivative at zero
have magnitudes below one. For u = |y| ≤ 1/4 the two nonzero
[Taylor series](../../../docs/math/airy.md) start at degrees zero and
one and advance by three, with magnitude ratios at most u³. Thus

```text
|Ai(y) − Ai(0)| ≤ u + (1+u) u³/(1−u³) < 4u.
```

Here p can reach 512 digits. Since e < −143067 and D = 4p ≤ 2048,
4u < 4·2^(−D). Add this symmetric rational error to the Ai(0)
enclosure and round with no binary shift. The original significand
and exponent need no conversion.

## Error bounds for Ei and Y

For 0 < u ≤ 1/4, each of Ei(±u) and Y₀(u) is of the form
A + B ln(u) + R(u), with the same A and B on both sides of Ei
and |R(u)| ≤ 4u. Also |u Y₁(u) + 2/π| ≤ 4u. To see this, the
[Ei series](../../../docs/math/exp-integrals.md) after γ + ln(u)
has absolute sum at most u/(1−u).

For the [Y series](../../../docs/math/bessel-second.md) let
r = u²/4 ≤ 1/64 and L = γ + ln(u/2), so |L| ≤ 2 + 1/u.
Since Hₖ ≤ k and the sums of rᵏ, k rᵏ and k² rᵏ over k ≥ 1
are each at most 2r, the tails after the leading terms satisfy

```text
|Y₀(u) − 2L/π|   ≤ 2r (|L| + 1)   ≤ 4u
|u Y₁(u) + 2/π| ≤ 2r (3 + 2|L|) ≤ 4u.
```

For Ei and Y₀, extrapolate (1−d)f(t) + d f(t/2). This preserves
the constant and log terms exactly. The three remainders together
contribute at most 4t(1 + (d−1) + d) ≤ 8d 2^(−D).
Choose the opposite endpoint for the term with coefficient 1−d.
For Y₁, the constant cancels in
|2^(−d)Y₁(|y|) − Y₁(t)| ≤ 4(|y| + t)/t ≤ 8.
In that case pass the remaining shift d directly to binary rounding.

Use exact GMP rationals for the endpoint combinations and error
terms. The largest power of two introduced by the error bounds is
controlled by D. The original shift never determines an allocation.
Round the two magnitude endpoints with the requested sign and mode
under the caller's exponent bounds. Require matching results, newly
raised flags and the same nonzero ternary direction. This places
the returned number strictly on one side of the entire enclosure.
Only then write the possibly aliased destination and combine the
flags with the saved sticky flags. Otherwise increase precision up
to the existing Rust limit of 512 digits for Ai or 256 for Ei and Y, then report unsupported.

## Verification

The [regression](regression.c) checks the five deterministic modes
at 53 bits, including both signs of Ai and Ei, negative order, aliasing,
sticky flags, negative Y arguments and overflow. A separate
[Arb calculation](../../../tools/mpfr_origin.py) gives the truncated
significands and midpoint decisions using the analytic leading terms
and a symmetric error of 2⁻¹⁰⁰⁰. Regenerate with python-flint 0.9.0.

```sh
python3 -B tools/mpfr_origin.py | diff -u integrations/mpfr/upstream/standalone-origin-vectors.inc -
```

At 0.75·2⁻²⁰⁰⁰⁰⁰ stock MPFR 4.2.1 agrees for the positive input in
all five modes. At 0.75·2^emin_min its Y₀ and Y₁ results also agree,
but its Ei overflows toward the positive side. The leading terms
give a finite negative result near −3.1966·10¹⁸ there. The independent
bounds determine the expected Ei result.

The [standalone harness](README.md#testing-numkit-directly) runs the
regression separately from the upstream test programs. The earlier
large-argument limits in those programs still apply on this branch.
