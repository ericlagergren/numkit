# Directed gamma, log-gamma and digamma

The decimal [gamma family](../../crates/numkit/src/math/gamma/directed.rs)
uses the destination rounding mode. The logarithm returns the sign of Γ
separately. See [log-gamma](log-gamma.md) and [digamma](digamma.md) for
special values. For a positive integer n that fits `u32` and is at most the
destination precision plus 128, gamma checks storage for (n−1)! and
rounds that exact factorial. Other positive integer inputs use the
general path. Γ(½) uses integer square roots of bounds for π. The
digamma function at one is −γ, where γ is the Euler–Mascheroni constant.

## Recurrence and reflection

Let t = |x|. Compute the function at 1+t, shifting it up by integer steps
to a positive argument z at least as large as the working precision w.
Undo the shifts using a product for Γ, or a sum of reciprocals for ψ.
For x > 0 subtract ln x from ln Γ(1+x), or 1/x from ψ(1+x). For x < 0
use the reflection identities

    ln |Γ(x)| = ln π − ln |sin πx| − ln Γ(1−x)
    ψ(x) = ψ(1−x) − π cos(πx) / sin(πx).

Evaluate both half-turn functions on the original decimal to retain the
side of a pole. The sign of sin πx is the sign of Γ(x).

## Bounding the remainder

Use the Stirling expansion of ln Γ(z), with leading term
(z−½) ln z − z + ½ ln(2π). The correction starts positive and alternates.
Its kth term has magnitude

    aₖ (2k−2)! / (36ᵏ z^(2k−1)),   aₖ = |B₂ₖ| 6^(2k)/(2k)!.

For ψ(z) the leading term is ln z − 1/(2z). Subtract the same alternating
series with each magnitude multiplied by (2k−1)/z. On the positive axis
the [integral remainder](../real/DIGAMMA.md#finite-endpoint-bounds) has
the sign of the first omitted term and magnitude at most that term.
Integrating the digamma remainder from z to infinity gives the
[log-gamma bound](../real/COMPLETE_GAMMA.md#directed-evaluation).
Include the first omitted term as a signed interval touching zero.
This makes the truncation choice a performance decision. For z ≥ 10ʷ
the first term alone bounds either correction by 1/z.

For positive noninteger Γ at up to 70 requested digits, the first pass
uses one of three shorter shifted expansions. The
[table generator](../../tools/word_series.py) uses exact rational
arithmetic to bound the first omitted term and truncate each coefficient
to 320 binary bits. Convert each coefficient to a decimal interval with
outward rounding, evaluate the polynomial with interval arithmetic,
and add the signed remainder bound. An undecided pass proceeds to the
general directed refinement.

The power series for 3t cot(3t) gives a₁ = 3 and
(2k+1)aₖ = Σ aᵢ aₖ₋ᵢ for 1 ≤ i < k. Euler's formula gives
aₖ = 2 ζ(2k) (3/π)^(2k) ≤ 3. At scale S = 10^(2w), store integer lower
bounds by dividing each convolution downward. If earlier errors are at
most 4ⁱ/S, expanding the difference of two products bounds the next
error in units of 1/S by

    1 + 6 Σ 4ⁱ / (2k+1) ≤ 4ᵏ,   1 ≤ i < k, k ≥ 2.

Use that allowance for the upper coefficient. At most w terms enter a
pass. The coefficient table can require quadratic space.

## Boundaries

Near k = 1 or 2, form the decimal displacement h exactly. For |h| ≤ ¼,
0 < ψ′(k+h) ≤ 1/(k+h)² + 1/(k+h) < 4. Thus ln Γ(k+h) lies between
ψ(k) h and ψ(k) h + 2h². The two slopes are −γ and 1−γ. This avoids
expanding long runs of zeros inside the recurrence.

For Γ and ψ very close to an integer the existing leading-term shortcuts
retain the direction of the correction. In the general refinement loop
both endpoints must give identical destination encodings and status.
For inexact results the enclosure must also exclude that output.
The working precision doubles on disagreement. Some exact boundaries
could remain undecided. Unrepresentable intermediate results can give
`INSUFFICIENT_STORAGE`.

The [wide tests](../../crates/numkit/tests/wide_precision.rs) check the
first and last digits against MPFR at 15,000 bits. The [near-midpoint
test](../../crates/numkit/tests/gamma.rs) requires over 680 decimal
places to distinguish the result from a tie.
