# Gamma and log gamma on positive measurements

[`gamma_at(p)` and `ln_gamma_at(p)`](../../crates/numkit/src/real/sets/digamma/complete.rs)
enclose Γ and ln Γ on x > 0, with 1 through 96 significant digits.
For example, on [1, 2] both endpoint gamma values are one, but
`gamma_at(5)` gives [0.88560, 1].

The positive-axis restriction excludes negative arguments even where
Γ has an analytic continuation. Empty input stays empty. A nonempty
measurement without positive values gives `Undefined`. When both zero
and positive values occur, Γ and ln Γ are unbounded above as x tends
to zero from the right. Both produce `Partial(AtLeast(lower))`.

## Locating the minimum

The logarithm is strictly convex because its derivative [ψ](DIGAMMA.md)
increases on this axis. Γ is positive and has the same monotonicity
as ln Γ. Each function has a unique minimum at the zero of ψ. The
[implementation](../../crates/numkit/src/real/sets/digamma/complete.rs) stores a decimal
left endpoint L with 110 fractional digits. A unit test checks
ψ(L) < 0 and ψ(L + 10⁻¹¹⁰) > 0 by directed evaluation.

Outside this bracket the function is monotone. If the measurement
intersects the bracket, include the global lower bound

```text
ln Γ(x) ≥ ln Γ(L) − 10^−110.
```

Indeed ψ increases from −γ to 1−γ on [1, 2], so the magnitude of
the slope is below one throughout the bracket. The maximum on a
closed positive interval occurs at one of the endpoints. A clipped
measurement containing (0, 2] already covers the entire positive-axis
image, even when the upper ball projection overflows.

## Directed evaluation

The [endpoint kernel](../../crates/numkit/src/real/sets/digamma/complete/stirling.rs) uses the
following Stirling expansion with w working digits. If x < 3w, shift
to t = x + 3w and subtract ln x and the log of the product of x+j
for 1 ≤ j < 3w. This keeps very small x out of the product.
Otherwise use t = x.

```text
ln Γ(t) = (t−1/2) ln t − t + (ln(2π))/2
        + Σ_{1≤r<M} B_{2r}/(2r (2r−1) t^(2r−1)) + R.
```

Integrate the [signed digamma remainder](DIGAMMA.md#finite-endpoint-bounds)
from t to infinity. Stirling's leading asymptotic fixes the integration
constant. Since the digamma remainder inside the subtracted correction
lies between zero and B_{2M}/(2M u^(2M)), R lies between zero and
B_{2M}/(2M (2M−1) t^(2M−1)). The code includes this interval once the
term falls below 10^(8−w) in magnitude or M reaches 96. It uses exact
rational Bernoulli numbers and the [Machin series](../../crates/numkit/src/real/series.rs) for π.

At k = 1, 2 return ln Γ(k) = 0 exactly. Near these zeros form d = x−k
before rounding x. For |d| < 10^(−p−10) use

```text
ψ(k)d ≤ ln Γ(k+d) ≤ ψ(k)d + 3d².
```

For u ≥ 1/2, ψ′(u) is the sum of (u+j)⁻² over j ≥ 0. Integral
comparison bounds the sum by 1/u² + 1/u ≤ 6. Taylor's theorem gives
the two inequalities for either sign of d. At less severe cancellation
the Stirling calculation includes extra digits for the displacement.

Exponentiate directed log bounds to enclose Γ. At positive integers
through 257 use an exact factorial instead. Log gamma can stay finite
long after gamma would overflow.

## Limits and evidence

Work starts at w = p+32, reaching at most 234 digits and 702 shifts
in the Stirling path. Each evaluation of π permits 8w+18 terms.
The [logarithm](../../docs/math/certified-log.md) and
[exponential](../../docs/math/certified-exp.md) each allow up to
1024 working decimal places. The tiny-displacement formula uses
the [digamma budget](DIGAMMA.md#finite-endpoint-bounds).

Intervals and singleton balls retain their original endpoints.
Other balls use exact comparisons with the radius for coverage, then
project the valid endpoints outward at p+32 digits. Near a log zero
the projection can double to 8192 digits. At the cap the resulting
enclosure can be wider or include zero. A positive lower bound lost
to projection, failed certification or overflow of a required result
gives `RealError::Limit`.

The [tests](../../crates/numkit/tests/real/complete_gamma.rs) compare both measurement forms
with [Arb ranges](../../tools/complete_gamma_ranges.py), check MPFR
points and verify both sides of 1 and 2 at distance 10⁻⁵⁰⁰⁰.
Run from the repository root with python-flint 0.9.

```sh
python3 tools/complete_gamma_ranges.py | diff -u crates/numkit/tests/real/complete_gamma_ranges.txt -
cargo test --locked --features real --lib stationary_bracket
cargo test --locked --features real,solve --test real complete_gamma::
```

## Complete Euler beta

[`x.beta_at(&y, p)` and `x.ln_beta_at(&y, p)`](../../crates/numkit/src/real/sets/digamma/complete/beta.rs)
use independent measurements for the two shapes. The supported
positive values are at most 10⁶, at 1 through 80 digits. For example,
B([1, 4], 1) gives [1/4, 1] at two digits.

For positive x and y the integral

```text
B(x,y) = ∫₀¹ t^(x−1) (1−t)^(y−1) dt
```

decreases in each coordinate. The minimum occurs at the two upper
endpoints and the maximum at the two lower endpoints. This remains
true after taking logs. The integral diverges as either shape
approaches zero with the other fixed and positive. If both shapes
have a positive choice but either also includes zero, both functions
give a partial ray unbounded above. Otherwise a nonempty input with
no positive pair gives `Undefined`. An empty measurement takes
precedence over both cases.

Determine coverage on the original inputs, then project only the
required ball endpoints at p+32 digits. Evaluate

```text
ln B(x,y) = ln Γ(x) + ln Γ(y) − ln Γ(x+y).
```

An inexact sum needs a bound on ln Γ over the whole rounded sum.
Up through one, use monotonic decrease. Above that, use the
stationary-aware enclosure at p+16 digits. A small logarithm can
lose relative precision through cancellation. Exponentiation for B
uses the same certified kernel as Γ. When the shapes differ sharply,
intersect with bounds from B(x,1) = 1/x and monotonicity in either
coordinate. For two small shapes the identity
B(x,y) = B(x+1,y) + B(x,y+1) also gives B(x,y) ≤ 1/y + 1/x.

For a unit shape compute the reciprocal directly. For two integers
through 256 form the exact reciprocal denominator
(x+y−1) binomial(x+y−2, x−1). For a denominator t very close to one,
put d = t−1 before rounding and use d/t ≤ ln t ≤ d. Excessive
precision or shape, unrepresentable results, lost required
positive endpoints and failed certification give `RealError::Limit`.

The [tests](../../crates/numkit/tests/real/complete_beta.rs) include severely unequal shapes,
the recurrence x B(x,y) = (x+y) B(x+1,y), symmetry and
[Acb incomplete beta at z = 1](../../tools/complete_beta_ranges.py).
To regenerate with python-flint 0.9 and check the results, run

```sh
python3 tools/complete_beta_ranges.py | diff -u crates/numkit/tests/real/complete_beta_ranges.txt -
cargo test --locked -p numkit --features real,solve --test real complete_beta::
```
