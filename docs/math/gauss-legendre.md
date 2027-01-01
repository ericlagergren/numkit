# Gauss–Legendre quadrature

Build a [`GaussLegendre` rule](../../crates/numkit/src/quadrature.rs) once
and reuse it for smooth integrands on finite intervals. The order sets
the number of samples. The precision sets the number of significant
digits in the returned decimal estimate.

```rust
use numkit::{Decimal, GaussLegendre};

let rule = GaussLegendre::new(16, 30)?;
let lo = Decimal::ZERO;
let hi = Decimal::ONE;
let area = rule.integrate(&lo, &hi, |cx, x| Ok(cx.exp(x)))?;
let back = rule.integrate(&hi, &lo, |cx, x| Ok(cx.exp(x)))?;
assert_eq!(area, -back);
assert_eq!(area.to_string(), "1.71828182845904523536028747135");
# Ok::<(), Box<dyn std::error::Error>>(())
```

This is a fixed-order estimate. Compare results at higher orders when
assessing sampling error. Increasing arithmetic precision alone does
not remove this error. A finite grid can miss narrow features, rapid
oscillations and singular behavior. For a guaranteed bound, use
[`Interval::integrate_range`](../../crates/numkit/src/adaptive.rs)
with a valid enclosure of the integrand on every subinterval.

## Construction

Choose a positive `u32` order n and positive output precision p with
p + 24 ≤ `Context::MAX_PRECISION`. Generate the positive zeros of Pₙ
in descending order from the cosine seeds cos(π(4k − 1)/(4n + 2)),
starting at k = 1. Compute each seed with 20 decimal digits. At the
largest order the first seed is about 1.5 × 10⁻¹⁹ below 1, roughly 15 steps
on this grid. Form 4k − 1, 4n + 2 and 2j − 1 using 64-bit indices.
Newton refinement, weights and subsequent integration use p + 24 digits.
With P₀ = 1 and P₁ = x, the formulas are

```text
j Pⱼ = (2j − 1) x Pⱼ₋₁ − (j − 1) Pⱼ₋₂
P′ₙ = n (Pₙ₋₁ − x Pₙ) / (1 − x²)
x_next = x − Pₙ / P′ₙ
weight = 2 / ((1 − x²) P′ₙ²)
```

Require the absolute Newton correction to be at most 10⁻⁽ᵖ⁺¹²⁾ and
repeat that check at the accepted root. The default limit is 32 updates
per positive root. Use `with_iteration_limit` to supply any `u32` budget.
A zero budget only permits the one-node midpoint rule. An odd-order
rule obtains its middle node at zero without iteration. Reflect the
positive nodes and weights by symmetry. The checks require strictly
ordered interior nodes, positive weights and a weight sum within
10⁻⁽ᵖ⁺⁶⁾ of 2. These numerical checks can reject a bad rule, but they do
not certify the accuracy of a node. `nodes_weights()` exposes the stored
pairs in increasing order on [−1, 1].

With L iterations per root, construction uses O((L + 1)n²) decimal
operations plus the cosine seeds and stores O(n) pairs. Each integration
uses O(n) additional decimal operations, n callbacks and one exact
weighted accumulation. The work per decimal operation depends on precision
and input sizes. Equal limits return zero without calling the integrand.

Choose these parameters according to the time and space available.
In particular, the largest representable order is impractical. The
rule reserves storage for all n pairs up front and again for n mapped
samples during integration. Capacity overflow or an allocator refusing
either reservation returns `Arithmetic(ConversionError::Range)`. This
does not make allocations inside decimal arithmetic fallible.

## Applying the rule

For ordered endpoints a and b, form m = a/2 + b/2 and h = b/2 − a/2 with
fused products so the full width need never fit. Map each node x to
m + hx and each weight w to hw. The coordinate calculation retains extra
digits up to the difference between the largest endpoint's adjusted
exponent and that of h. The sum of p, 24 guard digits and the extra
digits must fit `Context::MAX_PRECISION`. Check all nodes for strict
ordering and interior membership before sampling.

On a short translated interval such as [10⁶⁰⁰, 10⁶⁰⁰ + 1], subtract the
origin directly from the supplied node before rounding it. Each callback
receives a fresh half-even context at p + 24 digits. Reversed limits
visit the same increasing sequence and negate the estimate.

The scaled weights and returned samples are finite decimals.
[`DecimalDot`](../../crates/numkit/src/reduction/big/stream.rs) accumulates
their exact products before one final half-even rounding to p digits.
Exact accumulation can require storage for intermediate coefficients.
The storage and exponent limits of the underlying decimal operations
still apply. Errors in nodes, weights, coordinate mapping and callback
values remain in the estimate.

| Failure | Meaning |
| --- | --- |
| `InvalidParameters` | Zero order or precision, or no room for the guard digits |
| `NoConvergence` | Iteration budget exhausted or node and weight checks failed |
| `Resolution` | Coordinate precision budget exceeded or nodes could not be separated |
| `Arithmetic` | Nonfinite data, storage or arithmetic limits, or a callback error |

A callback that leaves underflow, overflow, division by zero, invalid
arithmetic or insufficient storage flagged also causes failure. Ordinary
inexact rounding is expected.

## Checks

In exact arithmetic the n-node rule integrates every polynomial through
degree 2n − 1. The [tests](../../crates/numkit/tests/gauss_legendre.rs)
check the moments of xᵏ on [0, 1] against exact rational 1/(k + 1)
through that degree for all orders 1 through 12. Absolute errors must
be at most 10⁻ᵖ for p = 1, 16, 48 and 96. There are 624 cases. A
degree-four example with two nodes shows where the exactness ends.

The order-129 rule also reproduces the rounded moments of degrees 0, 2,
128, 256 and 257 on [−1, 1] at p = 16. A two-node rule at p = 4,097
integrates x² on [0, 1] to the rounded value of 1/3.

The [Arb generator](../../tools/gauss_legendre.py) computes 76 independent
node and weight pairs using `legendre_p_root`. It checks that each
640-bit enclosure determines a unique nearest 125-place decimal.
The [fixture](../../crates/numkit/tests/gauss_legendre.txt) also gives
e − 1, sin(1) and √π erf(1) for three smooth integrals. At order 48
and 72 digits the tests require absolute errors below 10⁻⁷⁰ for exp
and cosine on [0, 1] and exp(−x²) on [−1, 1].

Run from the root with python-flint 0.9.0 and FLINT 3.6.0 to regenerate
the references. The Rust tests need no Python installation.

```sh
python3 -B tools/gauss_legendre.py > crates/numkit/tests/gauss_legendre.txt
cargo test --locked --features alloc --test gauss_legendre
```
