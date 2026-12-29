# Exact discrete functions

With `alloc`, [`numkit::discrete`](../../crates/numkit/src/discrete.rs)
accepts nonnegative `u32` indices. The functions return exact integers or
reduced fractions. To obtain a rounded decimal from a fraction, use
`Rational::to_decimal` with a destination context.

| Function | Result | Limit |
| --- | --- | --- |
| `factorial(n)` | `BigUint` product 1 · 2 · … · n, with 0! = 1 | `MAX_FACTORIAL` = 100,000 |
| `binomial(n, k)` | `BigUint` number of k-element subsets of n items | `MAX_BINOMIAL_TERMS` = 10,000 factors after symmetry |
| `fibonacci(n)` | `BigUint` Fibonacci number Fₙ with F₀ = 0 and F₁ = 1 | Every `u32` index (`MAX_FIBONACCI` = `u32::MAX`) |
| `harmonic(n)` | `Rational` sum of 1/j for 1 ≤ j ≤ n, with H₀ = 0 | Every `u32` index (`MAX_HARMONIC` = `u32::MAX`) |
| `bernoulli(n)` | `Rational` coefficient Bₙ in t/(exp(t) − 1) = Σ Bₙ tⁿ/n! | Every odd index, available row storage for even indices |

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
  A `u32` index needs at most 32 doubling steps. By induction Fₖ₊₁ ≤ 2ᵏ,
  so the larger member of the final pair fits in n+1 bits. Both the
  output and the working integers grow linearly in bit length with n.
  Choose an index that leaves room for the multiplication scratch space.
- [Harmonic numbers](harmonic.md) use a balanced tree of n−1 rational
  additions for n > 0. Its depth is at most 32. Each denominator divides
  the least common multiple of 1 through n. Both components take O(n)
  bits, including the intermediate sums before final reduction.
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

### Bernoulli storage

`MAX_EVEN_BERNOULLI` retains the historical value 1,024 for compatibility.
The exact recurrence can continue beyond it. The [Riemann zeta
function](riemann-zeta.md) keeps its separate negative odd integer range.

Let h = ⌊m/2⌋. The last h entries of the first row are each at least h!.
For h ≥ 1 the factors from 2 through h give h! ≥ 2ʰ⁻¹. Those entries
therefore require at least h² bits in all. The recurrence returns
`ConversionError::Range` before allocating when even this lower bound
exceeds the entire address space. The square and the address space in
bits are calculated in `u128`. Failure to reserve the vector of m
integers also returns `Range`. The later allocations for their growing
magnitudes and temporary products can still exhaust memory. Callers
should allow for O(n² log n) bits of row storage.

On a 32-bit target the lower bound excludes every n ≥ 2²⁰. For smaller
n the coefficient bound above and the final factor n give fewer than
21n + 21 bits in each numerator. The denominator 2ⁿ(2ⁿ−1) takes 2n
bits. On 64-bit targets n fits in 32 bits, so the corresponding
numerator bound is 33n + 33 bits. The index shift for 2ⁿ uses n
directly and the recurrence multipliers are at most m.

For B₁₀₂₆ and B₁₀₂₈ the tests check the denominators by von
Staudt–Clausen. They also use Faulhaber's formula with p = 1,031.
Since p > n+1, none of the denominators contains p. Modulo p² only
the linear term p Bₙ survives in the sum 1ⁿ + 2ⁿ + … + (p−1)ⁿ.

The [Hurwitz zeta function](hurwitz-zeta.md) uses exact Bernoulli
coefficients to bound its Euler–Maclaurin tail.

## Verification

[The tests](../../crates/numkit/tests/discrete.rs) use Pascal's rule,
the additive Fibonacci recurrence (modulo 10¹⁸ at 1,000,000, 1,000,001
and 2²⁰, with bit lengths from GMP),
an alternating binomial identity for harmonic numbers and the Bernoulli
generating function independently of the tangent recurrence. They check
each limit, including the denominator of B₁₀₂₄ by von Staudt–Clausen.

```sh
cargo test --locked --features alloc --test discrete --test gamma
```

## Exact binomial quantiles

[`Binomial`](../../crates/numkit/src/discrete/distribution.rs) represents
the successes in n independent trials with a rational success probability
a/d. The integer weights have common denominator D = dⁿ. For probabilities
strictly between zero and one, both inverses return the least qualifying
count k.

| Method | Required inequalities | First cumulative integer weight |
| --- | --- | --- |
| `quantile(p)` | F(k−1) < p ≤ F(k) | At least ⌈pD⌉ when counting upwards |
| `isf(q)` | S(k) ≤ q < S(k−1) | At least ⌊qD⌋ + 1 when counting downwards |

Here F(k) = P(X ≤ k) and S(k) = P(X > k). On the descending sweep the
weight through k corresponds to P(X ≥ k). Equality with q means k−1 still
qualifies. The strict comparison handles this case even when q is exactly
on a jump. At q = 0, `isf` returns the upper support endpoint. At q = 1
it returns the lower endpoint. A point mass always returns its only count.

### Independent checks

The [reference generator](../../tools/discrete_quantiles.py) checks both
sides of each jump using integer binomial coefficients and exact fractions
or 8,192-bit Arb incomplete gamma enclosures for [Poisson](poisson.md).
The [Rust test](../../crates/numkit/tests/discrete_quantiles.rs) reads the
54 checked counts without external dependencies. The cases include both
limits on the Poisson rate, its largest supported count, and binomial
inputs at the trial and denominator budgets together.

SciPy 1.17 and [Boost.Math 1.83](../../tools/discrete_quantiles.cpp) also
check 48 of the counts and both adjacent probabilities in binary64.
Boost's upward rounding policy matches the least-count convention.
The other six input probabilities underflow to zero in binary64.

Run from the repository root with python-flint 0.9, SciPy and Boost headers
installed to reproduce the comparison.

```sh
data=crates/numkit/tests/discrete_quantiles.txt
python3 tools/discrete_quantiles.py | diff -u "$data" -
c++ -std=c++17 tools/discrete_quantiles.cpp -o /tmp/discrete-quantiles
/tmp/discrete-quantiles < "$data"
cargo test --locked --features alloc --test discrete_quantiles --test binomial_distribution
```
