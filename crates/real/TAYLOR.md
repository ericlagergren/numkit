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

### Tangent and hyperbolic tangent

Use [`tan()` in radians and `tanh()`](src/taylor/tangents.rs).
Tangent first checks that the width of the entire argument range
including the remainder is strictly less than a certified lower bound
for π. Both endpoint cosines must have the same strict sign. Consecutive
zeros of cosine are π apart and each changes the sign, so the two tests
exclude every pole. Either check by itself can miss a pole. Report
`RealError::Unresolved` if a possible pole remains, since a model's
range may include values its argument never takes. The existing circular
reduction limit of 32 halvings to magnitude at most 1/2 still applies.

Both functions increase on the certified range. Enclose their values
at the endpoints and take the hull. Let σ = 1 for tan and −1 for tanh.
From f′ = 1 + σ f², the Taylor coefficients at any point satisfy

    c₀ = f(x)
    c₁ = 1 + σ c₀²
    (k+1)cₖ₊₁ = σ sum_{j=0}^k cⱼ cₖ₋ⱼ    for k ≥ 1.

Apply this recurrence at a point inside the range and substitute the
full displacement model by Horner evaluation. Repeat the recurrence
over the hull of function values to bound the first omitted coefficient
at every possible Lagrange point. Multiply by the corresponding power
of the displacement range and add to the polynomial error. Wide ranges
or arguments close to a pole can give broad bounds or arithmetic errors.

With p equal to the working precision plus 24 guard digits, for x ≥ 2p
we have 0 < 1 − tanh(x) < 2 exp(−4p) < 2 × 10⁻ᵖ. Use odd symmetry
for negative x. If the full range lies on one such side the model keeps
the limiting constant and a signed remainder, avoiding large powers.

The [tests](tests/taylor_tangents.rs) compare rational coefficients and
Arb values and check nonlinear inputs, one or two poles, both sides
of π/2 at very short distances and the signed limits at large magnitude.

```sh
cargo test --locked -p numkit-real --test taylor_tangents
```

### General limits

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
