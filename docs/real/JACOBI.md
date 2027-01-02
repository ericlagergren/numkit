# Jacobi elliptic functions of two measurements

[`jacobi_sn_at`, `jacobi_cn_at` and `jacobi_dn_at`](../../crates/numkit/src/real/sets/jacobi.rs)
use independent measurements of the argument u and squared modulus m.
The inputs are finite u and 0 ≤ m ≤ 1, at 1 through 96
digits. At m = 0 they give sin u, cos u and 1. At m = 1 they give
tanh u, sech u and sech u. For example, at u = 8 and m in [1/2, 1],
sn and cn each span [−1, 1] even though the argument is fixed.

## Amplitude and extrema

Let φ be the continuous increasing amplitude with F(φ|m) = u and
φ(0) = 0. The first-kind integral has positive integrand
1/√(1−m sin²θ). For positive φ it increases with m. For m < 1 this
argument holds through every quadrant because the integrand remains
positive and periodic. At m = 1 use the inverse on (−π/2, π/2),
where F tends to ±∞ at the boundaries. For a positive u the limiting
amplitude still lies below each amplitude at m < 1.

Consequently φ increases with u and decreases with m for positive u.
For negative u it increases with m by oddness. A rectangle's two
extreme amplitudes therefore occur at corners. Evaluate sin φ and
cos φ there using the [directed Jacobi kernels](../math/jacobi-elliptic.md).
Also include every possible stationary value between those amplitudes.

At φ = kπ/2 the corresponding argument is kK(m), where the
[quarter period K](../math/elliptic-integrals.md) increases
from π/2 towards infinity. Suppose the argument interval is [a, b].
A positive index can occur only if b > 0 and

```text
max(1, ceil(a/K_high)) ≤ k ≤ floor(b/K_low).
```

Here K_low and K_high enclose K over the parameter range. Use one
as the lower index if a ≤ 0 or K_high is infinite. Otherwise divide
downward for the lower index and upward for the upper index. Keep
both endpoints and repeat for [−b, −a], reflecting sn. Include the
zero turn separately. If both parameter endpoints equal one, there
are no nonzero turns.

The values at the turns depend only on k modulo four. Starting with
the first possible index, test the first representative of each class
against the last index. Only the remainder is converted to a machine
integer. If the working precision cannot resolve consecutive indices,
include all four classes. Rounding can include extra extrema. At odd
k include the corresponding ±1 for sn, at even k the corresponding
±1 for cn. The number of tests is independent of the number of cycles.

## Bounds for dn

For fixed m, dn = √(1−m sin²φ) has value √(1−m) at odd multiples
of K and 1 at even multiples. Use these values and the directed
endpoints. For varying m, enclose sn² first, multiply by the interval
for m and take the outward square root of one minus the product.
Treating sn² and m independently can overestimate the image.

A second bound can keep the lower endpoint positive. Put D = dn(u|m).
The derivative identity D′ = −m sn cn gives

```text
(D′)² = (1−D²)(D²+m−1) ≤ (1−D²)D².
```

Where 0 < D < 1 this gives |(arcosh(1/D))′| ≤ 1. At D = 1 the
continuous function arcosh(1/D) vanishes. Integrating on each
intervening segment and using D(0) = 1 gives arcosh(1/D) ≤ |u|.
Thus D ≥ sech(max |u|), evaluated downward at m = 1. If this
optional estimate fails, for example because cosh overflows, keep
the square-root enclosure, whose lower endpoint may be zero.

## Budgets and checks

Intervals and singleton balls keep their exact endpoints. Other balls
are projected outward at p+24 digits. An empty input gives `Empty`.
A parameter outside [0, 1] or a failed corner evaluation gives
`RealError::Limit`. The scalar Jacobi kernel allows up to 256 working
digits. For the turn test, request K at the output precision plus
16 guard digits and the nonnegative part of the largest adjusted
argument exponent, capped at 256 digits in total. For varying m,
sn uses min(p+16, 96) digits before the turn test adds its guards.
Interval square roots use directed `sqrt_round`.

The [tests](../../crates/numkit/tests/real/jacobi.rs) compare 24 [theta-function
references](../../crates/numkit/tests/jacobi_elliptic.txt) and enclose
235 sampled triples across 15 rectangles. They check turns at an index
as large as 10³⁰+1, m within 10⁻¹⁰⁰ of one, signed zero, limiting
parameters and unsupported inputs. Reproduce with python-flint 0.9
from the repository root.

```sh
python3 -B tools/jacobi_ranges.py | diff -u crates/numkit/tests/real/jacobi_ranges.txt -
cargo test --locked --features real,solve --lib --test real jacobi::
```
