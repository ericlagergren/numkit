# Jacobi elliptic functions of two measurements

[`jacobi_sn_at`, `jacobi_cn_at` and `jacobi_dn_at`](../../crates/numkit/src/real/sets/jacobi.rs)
use independent measurements of the argument u and squared modulus m.
The supported rectangle is |u| ≤ 8 and 0 ≤ m ≤ 1, at 1 through 96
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
from π/2 towards infinity. Because 6K > 8, test only k from −5
through 5. Positive multiples use downward rounding at the smallest m
and upward rounding at the largest. Reflect these ranges for negative
indices. If only the upper parameter endpoint is one, there is no
finite upper limit for a positive multiple. If both endpoints equal
one there are no nonzero turns. A rounded overlap can add an extra
extremum. At odd k include the corresponding ±1 for sn, at even k
the corresponding ±1 for cn.

## Bounds for dn

For fixed m, dn = √(1−m sin²φ) has value √(1−m) at odd multiples
of K and 1 at even multiples. Use these values and the directed
endpoints. For varying m, enclose sn² first, multiply by the interval
for m and take the outward square root of one minus the product.
Treating sn² and m independently can overestimate the image.

A second bound keeps the lower endpoint positive. Put D = dn(u|m).
The derivative identity D′ = −m sn cn gives

```text
(D′)² = (1−D²)(D²+m−1) ≤ (1−D²)D².
```

Where 0 < D < 1 this gives |(arcosh(1/D))′| ≤ 1. At D = 1 the
continuous function arcosh(1/D) vanishes. Integrating on each
intervening segment and using D(0) = 1 gives arcosh(1/D) ≤ |u|.
Thus D ≥ sech(max |u|), evaluated downward at m = 1.

## Budgets and checks

Intervals and singleton balls keep their exact endpoints. Other balls
are projected outward at p+24 digits. Since all work boundaries are
representable, crossing one is detected even for a very small radius.
An empty input gives `Empty`. A rectangle outside the work window or
a failed scalar evaluation gives `RealError::Limit`. The scalar Jacobi
kernel allows up to 256 working digits. The quarter period uses
the scalar AGM at p+16 digits, or up to 112 digits when sn supplies
the bound for dn. Interval square roots use directed `sqrt_round`.

The [tests](../../crates/numkit/tests/real/jacobi.rs) compare 15 existing [theta-function
references](../../crates/numkit/tests/jacobi_elliptic.txt) and enclose
161 sampled triples across nine rectangles. They check the fifth
quarter period near ±8, m within 10⁻¹⁰⁰ of one, signed zero, limiting
parameters and unsupported inputs. Reproduce with python-flint 0.9
from the repository root.

```sh
python3 -B tools/jacobi_ranges.py | diff -u crates/numkit/tests/real/jacobi_ranges.txt -
cargo test --locked --features alloc --test real jacobi::
```
