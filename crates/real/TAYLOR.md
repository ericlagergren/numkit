# Taylor models of one measurement

Seed a variable with `RealSet::taylor(order, precision)`. The result
is empty for an empty input. Use the same seed for every occurrence
of the variable. An independently created seed denotes a different
measurement, even when its endpoints match. Arithmetic mixing two
seeds returns `RealError::Domain`.

For x in [0, 1], multiplying intervals for x and 1 − x gives [0, 1].
At order two the model uses h = x − 1/2 and the polynomial 1/4 − h².
It encloses the range in [0, 1/4] with zero remainder. Restriction to
[0.4, 0.6] yields [0.24, 0.25]. Restricting a model narrows the
polynomial range while retaining the full remainder.

## Enclosure argument

### Inverse hyperbolic functions

Use [`atanh()`, `asinh()` and `acosh()`](src/taylor/inverse_hyperbolic.rs)
on one seed. The full input range, including the signed remainder, must
lie inside (−1, 1) for atanh, or at or above 1 for acosh. A disjoint
range gives `RealError::Domain`. A partial overlap gives
`RealError::Unresolved`. If the acosh range starts at 1, its derivative
is singular. Return a zero polynomial and keep the full image in its
remainder. Asinh accepts every finite real argument.

For the point value use odd symmetry where applicable. At nonnegative
x evaluate atanh by its odd series through x = 1/2 and the difference
of the directed logarithms of 1 + x and 1 − x divided by two beyond it.
For asinh through x = 1 use twice atanh of x/(1 + √(1+x²)). For acosh
through x = 3/2 use twice atanh of √((x−1)/(x+1)). Both reduced
arguments lie in [0, 1/2]. Intersect rounding excess with this proved
range before the series evaluation. For larger asinh and acosh
arguments, use ln(x) + ln(1 + √(1 ± 1/x²)), respectively.

Let a be the expansion point inside the full range of Y. Fix
s = max(1, |a|) and d = (Y − a)/s. For any point x in that range
write bₖ for the coefficient of tᵏ in the derivative of f(x+s t)
with respect to t. Start with b₋₁ = 0. For atanh, s = 1 and
G = (1−x)(1+x). Comparing coefficients after multiplying the derivative
by 1−(x+t)² gives b₀ = 1/G and

    G bₖ = 2x bₖ₋₁ + bₖ₋₂.

For asinh use G = (x/s)² + (1/s)². For acosh use
G = ((x−1)/s)((x+1)/s). The derivative is
g(t) = (G + 2(x/s)t + t²)⁻¹ᐟ². Differentiating gives
(G + 2(x/s)t + t²)g′ = −(x/s+t)g. Thus b₀ = 1/√G and

    k G bₖ = −(2k−1)(x/s)bₖ₋₁ − (k−1)bₖ₋₂.

The degree k coefficient of f(x+s t) is bₖ₋₁/k. At x = a substitute
the full displacement model d by Horner evaluation, keeping all
product errors. Repeat the same interval recurrence over the full
input range with the same fixed s to enclose the first omitted
coefficient at the Lagrange point. Multiply by the corresponding
power of the full d range and add to the remainder. Wide domains or
small gaps to a singularity can give large bounds or arithmetic errors.

The [tests](tests/taylor_inverse_hyperbolic.rs) use exact rational
bounds on ln(2), ln(3) and ln(5/4). They include nonlinear inputs,
magnitudes 10⁻⁹⁰ and 10⁸⁰⁰, points close to 1 and singular endpoints.

```sh
cargo test --locked -p numkit-real --test taylor_inverse_hyperbolic
```

### Common model contract

Write a model as P(h) + R for h = x − c. The center c is a rounded
midpoint inside the outward-rounded seed interval. P is a polynomial
of degree at most n with interval coefficients. R is one interval
valid on the whole domain. There is one choice of real coefficients
inside their intervals that works for every x in the domain. With
these coefficients fixed, the true value differs from P(h) by an
integrable error r(x) in R. Only the error may vary with x. All
arithmetic on bounds uses outward rounding.

- The identity has polynomial c + h and zero remainder. Constants
  use a rounded interval for their only nonzero coefficient.
- Sums and differences combine like powers and remainders. Use the
  fixed coefficients of each operand to witness the new coefficients.
- For (P + R)(Q + S) the convolution supplies PQ. Keep powers up to
  n. Add the range of the discarded powers and the ranges of P S and
  (Q + S) R to the new remainder. This includes the R S term. The
  retained coefficients are still fixed by the two input polynomials.
- Compute power ranges using integer interval powers. In particular,
  even powers stay nonnegative across zero. Compose polynomials by
  Horner evaluation with the preceding operations.
- For exp(Y), choose a finite point a in the constant coefficient
  and put D = Y − a. Evaluate exp(a) times the first n + 1 terms of
  the exponential series in D, enclosing truncation after each
  product. Taylor's theorem bounds the remaining error by the range
  of exp(H) D^(n+1)/(n+1)!, where H is the hull of a and the full
  range of Y. Both exponentials use certified endpoint rounding.
- Integrate each power analytically over the outward-rounded seed
  interval. Enclose its weight from the values of h^(k+1)/(k+1) at
  the two endpoints. The fixed coefficient can be taken outside the
  integral, even if the weight vanishes by symmetry. Bound the integral
  of r(x) by multiplying the remainder interval by the domain width.
  This encloses the integral of the modelled function on that domain.
  Changing the domain endpoints can change the value of an integral
  in either direction. For a specified integration interval, choose
  enough precision that the seed domain matches it exactly.

## Limits and evidence

Orders range from 1 to 16, precision from 1 to 4,096 significant
digits and polynomial inputs from 0 to 65 coefficients. Decimal
arithmetic and exponential certification can impose further limits.
The coefficients bound the retained polynomial only. The remainder
places no bound on derivatives of the error. Wide domains or long
chains of products can give wide bounds even with high precision.

The [tests](tests/taylor.rs) check the two ranges above, independent
measurements, discarded powers, products of nonzero remainders and
2,355 exact polynomial samples. They compare exp(x) and exp(x − x⁴)
at nine points and five orders against [Arb bounds](tests/taylor.txt).
They also check the exponential integral on [0, 1] against independent
bounds for e − 1. At order 16 and 40 working digits its width is below
2 × 10⁻¹⁹.

Run from the repository root. Fixture regeneration uses python-flint
0.9.0 with FLINT 3.6.0.

```sh
python3 -B crates/real/tools/taylor.py | diff - crates/real/tests/taylor.txt
cargo test --locked -p numkit-real --test taylor
```
