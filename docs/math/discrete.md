# Exact discrete functions

With `alloc`, [`numkit::discrete`](../../crates/numkit/src/discrete.rs)
accepts nonnegative `u32` indices. The functions return exact integers or
reduced fractions. To obtain a rounded decimal from a fraction, use
`Rational::to_decimal` with a destination context.

| Function | Result | Limit |
| --- | --- | --- |
| `factorial(n)` | `BigUint` product 1 · 2 · … · n, with 0! = 1 | `MAX_FACTORIAL` = 100,000 |
| `binomial(n, k)` | `BigUint` number of k-element subsets of n items | `MAX_BINOMIAL_TERMS` = 10,000 factors after symmetry |
| `fibonacci(n)` | `BigUint` Fibonacci number Fₙ with F₀ = 0 and F₁ = 1 | `MAX_FIBONACCI` = 1,000,000 |
| `harmonic(n)` | `Rational` sum of 1/j for 1 ≤ j ≤ n, with H₀ = 0 | `MAX_HARMONIC` = 10,000 |
| `bernoulli(n)` | `Rational` coefficient Bₙ in t/(exp(t) − 1) = Σ Bₙ tⁿ/n! | `MAX_EVEN_BERNOULLI` = 1,024 for even indices |

**B₁ = −1/2.** Every larger odd index gives zero without using the
recurrence. A binomial coefficient with k > n is zero. Otherwise replace
k by min(k, n−k) before testing the term limit. Exceeding an applicable
limit returns `ConversionError::Range` before constructing any large value.

## Algorithms and work bounds

- Factorial uses the same balanced integer product as
  [gamma](../../crates/numkit/src/math/gamma.rs). Every factor fits
  17 bits. The largest product occupies at most 1,700,000 bits.
- Binomial divides the product of the k largest consecutive factors
  ending at n by k!. The numerator fits 32k bits. Taking n separately
  permits n = `u32::MAX` with no overflow of an exclusive upper limit.
- Fibonacci reads the index from its most significant bit. Starting
  with a = Fₖ and b = Fₖ₊₁, doubling gives F₂ₖ = a(2b−a) and
  F₂ₖ₊₁ = a² + b². A set bit advances the pair once by addition.
  The limit allows at most 20 doubling steps. By induction Fₖ₊₁ ≤ 2ᵏ,
  so the larger member of the final pair fits in n+1 bits.
- Harmonic numbers use a balanced tree of rational additions. Each
  partial denominator divides the product of its indices and thus n!.
  Its numerator is at most n times that product. Both product and
  addition trees have logarithmic depth.
- For n = 2m > 0, form the positive tangent number Tₘ, the derivative of
  order 2m−1 of tan at zero. The identity tan(x) = cot(x) − 2 cot(2x)
  and the Bernoulli generating function give
  Bₙ = (−1)^(m−1) n Tₘ / (2ⁿ (2ⁿ−1)). Perform the reduction once.

For the tangent recurrence put P₀(t) = t. Differentiating at t = tan(x)
gives Pᵣ₊₁(t) = (1+t²) Pᵣ′(t). In row k and column j ≥ k keep the
coefficient of t^(j−k+1) in P_{j+k−2}. The first row consists of
(j−1)! and the final diagonal entry is Tₘ. With d = j−k, the next
coefficient equals d times the preceding column in the current row
plus (d+2) times the same column from the previous row. Update left
to right so a single row suffices.

The row contains m integers and the recurrence performs m(m−1)/2 updates.
All coefficients are nonnegative and Pᵣ has degree r+1. Thus
Pᵣ₊₁(1) ≤ 2(r+1) Pᵣ(1), so each coefficient is bounded by 2ʳ r! for
r ≤ n−2. These are integer size bounds. Actual allocations also include
arithmetic scratch space.

The [Hurwitz zeta function](hurwitz-zeta.md) uses exact Bernoulli
coefficients to bound its Euler–Maclaurin tail.

## Verification

[The tests](../../crates/numkit/tests/discrete.rs) use Pascal's rule,
the additive Fibonacci recurrence (modulo 10¹⁸ at the largest index),
an alternating binomial identity for harmonic numbers and the Bernoulli
generating function independently of the tangent recurrence. They check
each limit, including the denominator of B₁₀₂₄ by von Staudt–Clausen.

```sh
cargo test --locked --features alloc --test discrete --test gamma
```
