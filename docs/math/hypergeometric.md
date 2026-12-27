# Real hypergeometric series

The [Decimal context methods](../../crates/numkit/src/math/hypergeometric.rs)
with `alloc` take the upper parameters first, then the lower parameter c
and finally the argument x.

| Method | Function | Nonterminating range |
| --- | --- | --- |
| `hyp0f1(c, x)` | Confluent hypergeometric limit ₀F₁ | −16 ≤ x ≤ 16 |
| `hyp1f1(a, c, x)` | Kummer ₁F₁ | −16 ≤ x ≤ 16 |
| `hyp2f1(a, b, c, x)` | Gauss ₂F₁ | −1/2 ≤ x ≤ 1/2 |

For nonterminating series each parameter has magnitude at most 16.
Terminating polynomials allow parameters and arguments of magnitude up
to 64. Nontrivial inputs require at most 64 coefficient digits per operand
and a minimum nonzero magnitude of 10⁻⁶⁴. Out-of-range inputs return a
quiet NaN with `INSUFFICIENT_STORAGE`. NaNs propagate normally. Infinite
operands signal `INVALID_OPERATION`.

## Termination and poles

Write t₀ = 1. The term ratio is

```text
t_(k+1) / t_k = x product_(upper a) (a+k) / ((c+k)(k+1)).
```

An upper parameter −n with n a nonnegative integer terminates the series
at degree n. Choose the smallest such degree. A lower parameter −m with m
a nonnegative integer signals `INVALID_OPERATION` unless termination occurs
at degree n ≤ m. The pole check comes before returning 1 at x = 0.

A terminating polynomial includes terms 0 through n and takes precedence
over cancelling coincident parameters. For example ₁F₁(−1; −1; 2)
equals 1 + 2 in this convention. The method forms the exact rational sum
and converts it once with the caller's context.

For a nonterminating ₂F₁ in range, Euler's transformation can also yield
a rational result. If c − a or c − b is a nonpositive integer, the
implementation evaluates the terminating polynomial in

```text
(1−x)^(c−a−b) ₂F₁(c−a, c−b; c; x)
```

using exact fractions. A zero polynomial value gives zero immediately.
For a reduced exponent n/d, an exact rational d-th root of 1−x allows
the power to be evaluated exactly as well. Otherwise the solver returns
to the original series. Rational conversions
follow the usual rules, including invalid operation for a repeating
quotient under unlimited precision.

## Tail bounds

Otherwise the solver requires at most 128 requested digits. It forms
each ratio's numerator and denominator exactly. Directed term bounds use
positive magnitudes with the signs applied separately to the running sum.

For k ≥ 128 each shifted parameter lies between 7k/8 and 9k/8. The
absolute ratio for ₂F₁ is then at most (9/8)² / (2 × 7/8) = 81/112.
The bounds for ₁F₁ and ₀F₁ are at most 16 × 9/(7k) and 128/(7k²)
respectively. All three are below 3/4. The tail has the first omitted
term's sign, including for alternating terms, and at most four times its
magnitude.

Both endpoints of the resulting interval must round to the same value
and inexact flags. The working precision starts 32 digits above the
request and doubles up to 512 digits. Each attempt allows 4,096 recurrence
steps. Unresolved rounding, including unrecognized exact values, returns
a quiet NaN with `INSUFFICIENT_STORAGE`. These bounds have no formal proof
of correct rounding.

The [tests](../../crates/numkit/tests/hypergeometric.rs) compare the three
functions with [mpmath references](../../tools/hypergeometric.py) computed
at 270 and 360 digits. Other checks cover polynomial termination on a
denominator pole, rational transformations, the logarithm identity
₂F₁(1, 1; 2; 1/2) = 2 ln(2), and rounding of tiny corrections to one.
