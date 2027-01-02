# Power-log quadrature at a finite endpoint

[`integrate_power_log_tanh_sinh`](../../crates/numkit/src/real/taylor/arcsine/power_log.rs)
encloses the integral

    ∫₀¹ g(x) x^(α−1) (−ln x)^m dx,    α = a/b.

Supply a `PowerLog` with `numerator` a, `denominator` b and `log_power`
m, with 1 ≤ a ≤ b ≤ 4096 and 0 ≤ m ≤ 4. Use m = 0 for a pure power,
a = b for a pure logarithm and both for the ordinary integral. To put
the singular factor at the right endpoint, supply g(1−x). The change
of variables x = 1−u then weights g(u) by (1−u)^(α−1) (−ln(1−u))^m.

The callback returns a [Taylor model](TAYLOR.md) enclosing the same
bounded integrable factor g on every full seed, including both endpoints.
The weight stays outside the model. Its integral is finite and no
singular endpoint is evaluated. The routine uses the
[double-exponential partition](ARCSINE.md#double-exponential-coordinates)
and retains both tails on every refinement.

## Exact moments and directed bounds

Let Mⱼ,ₘ(x) be the integral of tʲ times the weight from 0 to x.
Set λ = j + α > 0 and L = −ln x. For x > 0,

    Mⱼ,ₘ(x) = x^λ Bₘ,
    B₀ = 1/λ,    Bₖ = (L^k + k Bₖ₋₁)/λ.

To see this, integrate t^(λ−1) to t^λ/λ and differentiate
(−ln t)^k to −k (−ln t)^(k−1)/t. The lower boundary term vanishes
because u^k exp(−λu) tends to zero as t = exp(−u) tends to zero. The upper term is
x^λ L^k/λ and the remaining integral is k Mⱼ,ₖ₋₁(x)/λ. This proves
the recurrence, the zero primitive at x = 0, and

    Mⱼ,ₘ(1) = m! / (j + α)^(m+1).

At a finite interior node use outward intervals for ln x and exp(α ln x)
via the certified decimal kernels. Multiply by x for successive powers
and use b/(a+jb) for each reciprocal λ. At x = 1 set L = 0 directly.
The stored moment intervals refer to the **same exact boundary** for
both children of any subdivision.

Subtract primitives in increasing x order. As distance w to the nearer
endpoint decreases, x = w decreases on the left and x = 1−w increases
on the right. A small exact mass can have a negative computed lower
bound after subtracting two overlapping primitive intervals. Intersect
the mass enclosure with [0, upper primitive bound] and each higher
moment with the range of xʲ times that nonnegative mass. Both follow
from positivity of the weight. Never discard a panel because its
outward-rounded boundaries overlap.

Near x = 1 also keep w directly. On 0 ≤ w ≤ 1/2,

    w ≤ −ln(1−w) ≤ 2w,    1 ≤ (1−w)^(α−1) ≤ 2.

The first follows by integrating 1/(1−w), the second by 0 < α ≤ 1.
Thus for a right panel with distances r ≤ s its mass lies in

    [W, 2^(m+1) W],   W = (s^(m+1) − r^(m+1))/(m+1).

For α = 1 the upper multiplier improves to 2^m. Compute W outward,
using zero as a lower bound if needed. Intersecting both mass bounds
preserves the scale of even the last tail when 1−w rounds to include 1.

The [shared moment evaluator](../../crates/numkit/src/real/taylor/arcsine/moments.rs) uses raw
x moments for this measure on both sides. From Zⱼ = ∫ xʲ (x−c)^k dμ
obtain the next power by Z′ⱼ = Zⱼ₊₁ − c Zⱼ. Sum the Taylor coefficients
times the centered moments, include the signed uniform remainder times
the panel mass, and intersect with the range of g times that mass.

## Work and checks

The [refinement limits](ARCSINE.md#refinement-and-limits) apply.
Use order 1–8, precision 1–128 and at most 128 splits. With s splits
there are 2 + 2s model calls. Each new node needs at most one additional
interval logarithm and exponential and O((m+1)(order+1)) interval
operations for its moments. Only `TanhSinhStop::Target` certifies the
requested width. Budget and precision stops still include both tails.
Inconsistent models, invalid inputs and arithmetic failures can give
errors. Consistency checks alone cannot establish callback correctness.

The [tests](../../crates/numkit/tests/real/power_log.rs) compare all retained powers with exact
rational moments. They also check reflected polynomials, integrated
alternating series for exp(−x), signed remainders, both t = 6 endpoint
panels and the ordinary unweighted case.

```sh
cargo test --locked -p numkit --features real,solve --test real -- power_log:: arcsine::
```
