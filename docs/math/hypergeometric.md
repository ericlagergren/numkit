# Real hypergeometric series

The [Decimal context methods](../../crates/numkit/src/math/hypergeometric.rs)
with `special` take the upper parameters first, then the lower parameter c
and finally the argument x.

| Method | Function | Nonterminating range |
| --- | --- | --- |
| `hyp0f1(c, x)` | Confluent hypergeometric limit ₀F₁ | all finite x |
| `hyp1f1(a, c, x)` | Kummer ₁F₁ | all finite x |
| `hyp2f1(a, b, c, x)` | Gauss ₂F₁ | −1 < x < 1 |

Terminating polynomials accept any finite argument. Parameters must be
finite. The methods check the decimal widths required for the exact
shifts and products before aligning distant exponents. For degree n and
a common decimal grid of width w including shifts, each term ratio has
at most five rational factors with components below 10^w. Using the
product of denominators as a common denominator gives a bound of
5nw + digits(n+1) digits for partial sums, before cross multiplication.
The implementation probes storage using conservative bounds.

The recurrence indices and polynomial degrees must fit in a u32. A
refused allocation, unsupported range or exhausted recurrence index
returns a quiet NaN with `INSUFFICIENT_STORAGE`. NaNs propagate normally.
Infinite operands signal `INVALID_OPERATION`.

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

For a nonterminating ₁F₁ with a = c, evaluate exp(x) directly.
Otherwise Kummer's transformation gives
₁F₁(a; c; x) = exp(x) ₁F₁(c−a; c; −x). When c−a = −n is a negative
integer the transformed polynomial can prove an exact zero. For positive
integral c, multiplying by the rising product (c)ₙ makes the polynomial
monic with integer coefficients. The coefficient at degree k < n is
binomial(n,k) (c+k)ₙ₋ₖ, divisible by n!/k!. A rational root x must
therefore be an integer with n dividing xⁿ. This necessary condition
can reject a root without expanding the entire polynomial.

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

In finite precision, an exact transform may require many more terms
or power factors than the original series. If the geometric bound
below is already available at that index, try the original series
first. Revisit the transform once the working precision reaches its
cost. Exact contexts try it directly. Postponement never certifies
a value or discards a possible zero.

## Tail bounds

Otherwise the solver requires positive finite precision. It forms
each ratio's numerator and denominator exactly. Directed term bounds use
positive magnitudes with the signs applied separately to the running sum.

Let j ≥ 1 be the index of the first omitted term. Require j + c > 0
and j + a > 0 for every upper parameter. For every i ≥ j the absolute
ratio of term i+1 to term i is at most N/D, where

```text
N = |x| product_(upper a) (j + max(a, 0))
D = j (j + min(c, 0)).
```

Indeed, replacing i+1 by i in the denominator only increases the ratio.
Divide numerator and denominator by i². Each upper factor is bounded by
1 + max(a, 0)/i, with 1/i for each missing factor. All are nonincreasing.
The denominator is at least 1 + min(c, 0)/i, which is nondecreasing.
These inequalities give a uniform bound at j even when the early terms
shrink before growing again. Once N < D the remaining sum has magnitude
at most |t_j| D/(D−N). Its sign is that of t_j because the terms either
all agree in sign or alternate with strictly decreasing magnitude.

Both endpoints must round to the same value with the same inexact
flags, and the interval must exclude that rounded value. The working
precision starts 32 digits above the request and doubles on retry.
Unresolved rounding, including unrecognized exact values, returns
a quiet NaN with `INSUFFICIENT_STORAGE`. Convergence can be slow near
the boundary of the unit disk.

The [tests](../../crates/numkit/tests/hypergeometric.rs) compare the three
functions with [mpmath references](../../tools/hypergeometric.py) computed
at 270 and 360 digits. Other checks cover polynomial termination on a
denominator pole, rational transformations, the logarithm identity
₂F₁(1, 1; 2; 1/2) = 2 ln(2), and rounding of tiny corrections to one.
