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

Write a model as P(h) + R for h = x − c. The center c is a rounded
midpoint inside the outward-rounded seed interval. P is a polynomial
of degree at most n with interval coefficients. R is one interval
valid on the whole domain. There is one choice of real coefficients
inside their intervals that works for every x in the domain. With
these coefficients fixed, the true value differs from P(h) by an
integrable error r(x) in R. Only the error may vary with x. All
arithmetic on bounds uses outward rounding.

### Principal arcsine and arccosine

Use [`asin_acos()`](src/taylor/inverse_circular.rs) for the pair in
radians, or `asin()` and `acos()` separately. Check the full input
range, including the remainder. A range disjoint from [−1, 1] gives
`RealError::Domain`. A partial overlap gives `RealError::Unresolved`.
At a valid range touching either endpoint the derivative is singular.
Enclose the full angle range as the remainder of a zero polynomial.
This fallback loses dependence on the input, even on subintervals.

On a strict interior range choose an expansion point a inside it.
Both [angle kernels](src/series/inverse.rs) evaluate their own constants,
so a small positive arccosine near 1 keeps its relative accuracy.
For g(x) = 1/√(1−x²), write bₖ(a) = g⁽ᵏ⁾(a)/k!. Comparing powers
in (1−x²)g′(x) = x g(x) about a yields b₀ = g(a), b₋₁ = 0 and

    k (1−a²) bₖ = (2k−1) a bₖ₋₁ + (k−1) bₖ₋₂.

Use (1−a)(1+a) to preserve the gap near ±1. The arcsine coefficient
of degree k ≥ 1 is bₖ₋₁/k. Negate it for arccosine. The recurrence
makes bₖ positive for even k and gives it the sign of a for odd k.
Since bₖ′ = (k+1)bₖ₊₁, extrema occur at endpoints or at zero.
Enclose the coefficient of the first omitted degree at these points
over the full input range. Multiply by that power of the displacement
to enclose the Lagrange remainder. Add all errors from polynomial
substitution. Close to ±1, coefficients and remainders can grow
rapidly and intermediate values can exceed arithmetic limits.

The [inverse angle tests](tests/taylor_inverse_circular.rs) compare
against Arb and check that arccosine at 1 − 10⁻⁸⁰ has positive lower
bound and width below 10⁻¹¹⁵ at 80 significant digits.

```sh
cargo test --locked -p numkit-real --test taylor_inverse_circular
```

### General operations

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
