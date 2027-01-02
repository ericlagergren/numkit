# Real Riemann zeta

With `special`, [`Context::zeta(s)`](../../crates/numkit/src/math/zeta.rs)
accepts real decimal operands. For example, ζ(2) is about 1.644934 and
ζ(0.5) is about −1.460355.

| Argument | Result |
| --- | --- |
| Positive finite s other than 1 | Series or a one-sided estimate, positive finite precision |
| 1 | Positive infinity with `DIVISION_BY_ZERO` |
| Positive infinity | 1 |
| Either zero | −1/2 |
| Negative even integer | 0 |
| Negative odd integer −m | Exact rational −Bₘ₊₁ / (m + 1) when m + 1 fits in `u32` and its Bernoulli workspace can be reserved |
| Other negative finite s | Directed bounds from the functional equation at finite precision |
| Negative infinity | Quiet NaN with `INVALID_OPERATION` |

The [Bernoulli numbers](discrete.md) use B₁ = −1/2. For an exact Bernoulli
ratio the ordinary rules for rational division apply, including
`INVALID_OPERATION` on a repeating quotient under `Context::UNLIMITED`.
The general positive series reserves 64 digits below `Context::MAX_PRECISION`.
NaNs propagate under the context rules. Unsupported precision, an exact
context for reflection and unresolved rounding give a quiet NaN with
`INSUFFICIENT_STORAGE`.

## Negative arguments

For negative nonintegers and odd integers whose Bernoulli calculation
cannot be completed, put t = 1 − s and use

```text
ζ(s) = 2 sin(πs/2) Γ(t) ζ(t) / (2π)^t.
```

For example, ζ(−1025) uses the exact ratio −B₁₀₂₆/1026. For
ζ(−99,999,999,999,999,999) the Bernoulli index exceeds `u32` and the
reflected value overflows positively in the default decimal context.
The sign comes from the sine, whose argument is reduced before rounding
so that tiny offsets from a negative even integer survive. For |s| ≥ 10¹⁸,
the magnitude already exceeds the decimal range for all nonzero results.
The parity of floor(|s|/2) determines the overflow sign.

The computation encloses log-gamma and the other factors in logarithms
before exponentiating. It starts with 32 guard digits plus the adjusted
exponent of the argument when positive. If the bounds disagree on the
destination representation or flags, or fail to establish inexactness,
the working precision doubles within the context and storage limits.
Termination has not been proved for all reflected arguments.

The positive factor ζ(t) uses the series below near the pole. For
t ≥ ⌈p/2⌉ + 2 at working precision p, the ordinary sum of k⁻ᵗ takes at most
100 terms. The tail after k terms is at most k¹⁻ᵗ / (t − 1). For large
enough t the same integral comparison bounds ζ(t) directly above 1.

## Series for s > 0

Write ζ(s) = η(s) / (1 − 2¹⁻ˢ). Apply Euler's transform to the alternating
sum for η(s). Its term of index j starting at zero is

```text
2^(-j-1) sum_{i=0}^j (-1)^i binomial(j,i) / (i+1)^s.
```

The inner sum is the integral of (1 − exp(−t))ʲ against the Gamma(s, 1)
density. It therefore lies in [0, 1]. After N terms the omitted tail is
in [0, 2⁻ᴺ]. Collecting powers k⁻ˢ and scaling by 2ᴺ yields the exact
integer weights

```text
(-1)^(k-1) sum_{i=k}^N binomial(N,i),   1 ≤ k ≤ N.
```

The implementation updates these weights with an integer recurrence and
encloses the weighted sum with directed fused multiply-adds. For prime k
it bounds k⁻ˢ by [directed logarithms](certified-log.md) and
[exponentials](certified-exp.md), or by division by an exact integer power
when s is integral. Composite powers use products of previous bounds.

At working precision p, N = 4p. The solver starts with 28 guard digits
and doubles p as needed. It reserves the table of power bounds before
constructing the weights and signals `INSUFFICIENT_STORAGE` if the
allocator refuses the workspace. The distance from the pole determines
the extra digits needed in the denominator.
Both endpoints must agree on the destination representation and inexact
flags. There is no formal proof of the bounds or guarantee of success on
every rounding boundary.

## One-sided rounding near the limits

Near the pole, ζ(s) = 1 / (s − 1) + c(s) where 0 < c(s) < 1. For s > 0
the correction is the sum of k⁻ˢ minus the integral of t⁻ˢ from k to k+1.
These differences are positive and bounded by k⁻ˢ − (k+1)⁻ˢ. When the
correction is smaller than the last place of either directed reciprocal,
its positive sign suffices to resolve ordinary rounding boundaries.

For large s, integral comparison gives
0 < ζ(s) − 1 ≤ 2⁻ˢ (1 + 2 / (s − 1)).
For s near zero the moments of positive index above are bounded by the
first moment 1 − 2⁻ˢ < s. Thus −3s < ζ(s) + 1/2 < 0 for 0 < s < 1/4.
For small negative s the correction has the opposite sign since
ζ′(0) = −ln(2π)/2. When these corrections are sufficiently small, the
solver uses their sign directly.

The [reference generator](../../tools/riemann_zeta.py) checks mpmath at
360 and 450 digits. The [Arb generator](../../tools/zeta_reflection.py)
encloses reflected values above 256 digits and on both sides of a close
rounding midpoint. The [tests](../../crates/numkit/tests/riemann_zeta.rs)
also cover both sides of the pole at distance 10⁻⁵⁰⁰⁰, exponent limits and
all ten rounding modes at 128 digits.
