# Exact discrete functions

With `stats`, [`numkit::discrete`](../../crates/numkit/src/discrete.rs)
accepts nonnegative `u32` indices. The functions return exact integers or
reduced fractions. To obtain a rounded decimal from a fraction, use
`Rational::to_decimal` with a destination context.

The binomial constant below records a historical limit. `binomial`
accepts every pair of `u32` arguments.

| Function | Result | Index or work parameter |
| --- | --- | --- |
| `factorial(n)` | `BigUint` product 1 · 2 · … · n, with 0! = 1 | `MAX_FACTORIAL` = 618,821,159 on 32-bit targets and `u32::MAX` on 64-bit targets |
| `binomial(n, k)` | `BigUint` number of k-element subsets of n items | Every pair of `u32` indices, subject to integer storage |
| `fibonacci(n)` | `BigUint` Fibonacci number Fₙ with F₀ = 0 and F₁ = 1 | Every `u32` index (`MAX_FIBONACCI` = `u32::MAX`) |
| `harmonic(n)` | `Rational` sum of 1/j for 1 ≤ j ≤ n, with H₀ = 0 | Every `u32` index (`MAX_HARMONIC` = `u32::MAX`) |
| `bernoulli(n)` | `Rational` coefficient Bₙ in t/(exp(t) − 1) = Σ Bₙ tⁿ/n! | Every odd index, available row storage for even indices |

**B₁ = −1/2.** Every larger odd index gives zero without using the
recurrence. A binomial coefficient with k > n is zero. Otherwise replace
k by min(k, n−k). The historical `MAX_BINOMIAL_TERMS` constant retains
its value of 10,000 for compatibility. It no longer limits the calculation.

## Algorithms and work bounds

- Factorial uses the same balanced integer product as
  [gamma](../../crates/numkit/src/math/gamma.rs). For n > 0 the product
  tree covers [1, n), then a final multiplication includes n. Its
  exclusive endpoint fits even at `u32::MAX`. Each factor fits in 32
  bits, so n! takes at most 32n bits for n > 0.
- Binomial divides the product of the k largest consecutive factors
  ending at n by k!, in blocks when needed. After j factors the
  accumulator is C(n−k+j, j). Multiplying by the factors n−k+j+1
  through n−k+r and dividing by (j+1)⋯r gives C(n−k+r, r), so each
  division is exact. Taking the last numerator factor separately keeps
  the exclusive endpoint representable even at n = `u32::MAX`.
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
The exact recurrence can continue beyond it, including for negative odd
inputs to the [Riemann zeta function](riemann-zeta.md).

Let h = ⌊m/2⌋. The last h entries of the first row are each at least h!.
For h ≥ 1 the factors from 2 through h give h! ≥ 2ʰ⁻¹. Those entries
therefore require at least h² bits in all. The recurrence probes that
many bits of storage before computing the factorials and returns
`ConversionError::Range` if the byte count or allocation cannot fit.
Failure to reserve the vector of m integers also returns `Range`. The
later allocations for their growing magnitudes and temporary products
can still exhaust memory. Callers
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

## Factorial storage

For large integers `num-bigint` 0.5 stores the magnitude in a vector of
machine words. A Rust vector allocation can use at most `isize::MAX`
bytes. On a 64-bit target even the bound 32n fits comfortably within
this capacity for every `u32` index.

On a 32-bit target the vector holds at most ⌊(2³¹−1)/4⌋ unsigned
32-bit words, or 17,179,869,152 bits. With m = 618,821,159 the two
adjacent bit lengths satisfy

    bits(m!) = 17,179,869,127 ≤ 17,179,869,152 < 17,179,869,156 = bits((m+1)!).

To check these integers, evaluate ln Γ(n+1) / ln 2 using 160-bit MPFR.
Round the numerator down and the denominator up for a lower bound,
and reverse both directions for an upper bound. Round the division
outward in each case. Both bounds have the same floor for each n.
Adding one gives the bit length. Since factorials increase for n ≥ 1,
the first unrepresentable result is (m+1)!.

This limit describes the output type alone. Callers must allow for
available memory, intermediate products and multiplication scratch
space. An allocation can fail well before the type limit.

## Verification

[The tests](../../crates/numkit/tests/discrete.rs) use Pascal's rule,
the additive Fibonacci recurrence (modulo 10¹⁸ at 1,000,000, 1,000,001
and 2²⁰, with bit lengths from GMP),
an alternating binomial identity for harmonic numbers and the Bernoulli
generating function independently of the tangent recurrence. They check
each limit, including the denominator of B₁₀₂₄ by von Staudt–Clausen.

At 100,000! and 100,001! the tests compare a sequential product modulo
1,000,000,007, the number of trailing zero bits and the bit length from
GMP. On 32-bit targets they also check rejection above the vector limit
without constructing either adjacent factorial.

```sh
cargo test --locked --features stats --test discrete --test gamma --test inference
cargo test --locked --features stats --lib discrete::tests
```

## Binomial products

Each intermediate coefficient is bounded by its row sum, at most 2ⁿ.
For a block of b factors the numerator including the accumulator takes
at most n+1+32b bits, and its denominator takes at most 32b bits.
Let V be the bit capacity of a vector of machine words occupying at
most `isize::MAX` bytes. Choosing b ≤ ⌊(V/2 − 2³²)/32⌋ leaves at least
half the capacity for extra limbs and shifts. The bound is evaluated
in `u128`. A block covers up to 134,217,727 factors on 32-bit targets
and every possible k on 64-bit targets. Actual memory use includes
both products and arithmetic workspace. Callers must choose inputs
that fit the available resources.

For 10,001 factors the tests compare bit lengths and residues from
Python's `math.comb` in the middle of a row and at n = `u32::MAX`.
The internal test forces short blocks and compares against a recurrence
along the row, including partial final blocks.

## Exact hypothesis tests

The [inference routines](../../crates/numkit/src/inference.rs) accept
table totals and untied pair counts through `u32::MAX`. The historical
`MAX_OBSERVATIONS` value of 20,000 is retained for compatibility.
The table total is checked before adding margins. The sign test checks
each untied pair before incrementing the positive count, then obtains
the negative count by subtraction. Ties count toward the slice length
only. A sample consisting entirely of ties still returns `Invalid`.

For a table with total n, first row r and first column s, the support
is max(0, r−(n−s)) through min(r, s). Fisher's test visits each
possible count k once. Its weight C(s,k) C(n−s,r−k) and the sum of
selected weights are bounded by C(n,r) ≤ 2ⁿ. Advancing to k+1 first
multiplies the weight by (s−k)(r−k), which fits in `u64`, then divides
by (k+1)(n−s−(r−k)+1). Both denominator factors fit in `u32` because
k < r at every advance and r−k ≤ n−s. The temporary product takes
at most n+64 bits.

The sign test uses a total weight 2ⁿ and sums at most half a binomial
row, taking the complement or doubling a tail when needed. Its
temporary product takes at most n+32 bits. The denominator itself
requires n+1 bits before reduction.

These bounds describe arithmetic sizes. They do not guarantee enough
memory or time for the initial binomial products, the support sweep
and the final fraction reduction. Large balanced margins can be
especially costly. Applications accepting untrusted counts should
check them before starting the test.

## Exact binomial quantiles

[`Binomial`](../../crates/numkit/src/discrete/distribution.rs) represents
the successes in n independent trials with a rational success probability
a/d. The integer weights have common denominator D = dⁿ. The historical
`MAX_TRIALS` (4,096) and `MAX_BITS` (65,536) constants remain for source
compatibility. Construction accepts `u32` trial counts and checks a
bit-width bound for `dⁿ` against the platform's integer capacity. Large
denominators also require a successful storage probe. Later allocations
during exponentiation or summation can still exhaust memory. Each tail
or quantile can visit up to n+1 weights. For probabilities strictly
between zero and one, both inverses return the least qualifying count k.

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
54 checked counts without external dependencies. The cases include
Poisson rates from 10⁻⁴⁰⁹⁶ to 4,096, a count of 16,383 and binomial
inputs at the former trial and denominator budgets together.
The [binomial distribution tests](../../crates/numkit/tests/binomial_distribution.rs)
also cover larger trial counts, wide probabilities and storage rejection
before exponentiation.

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
cargo test --locked --features stats --test discrete_quantiles --test binomial_distribution
```
