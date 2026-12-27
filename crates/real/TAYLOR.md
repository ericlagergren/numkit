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

## Integrate a subinterval

Use `integral()` for the full outward-rounded seed domain,
`integral_on(&interval)` for a closed subinterval or
`integral_between(&a, &b)` for exact decimal endpoints in either order.
Both endpoints must be finite and inside the domain, even when equal.
Reversing the limits negates the result. The original remainder applies
throughout the subinterval and its contribution scales with the signed
width. For x² modeled at order one on [−1, 1] the remainder is [0, 1].
Integration from 1/2 to 0 gives [−1/2, 0].

For endpoints a and b let u = a − c and v = b − c with c the original
model center. Compute the signed width b − a before translation. The
integral of each centered power is that width times its average

    (uᵏ + uᵏ⁻¹ v + … + vᵏ)/(k + 1).

This [paired recurrence](src/polynomial/integral.rs) avoids the subtraction
of nearly equal rounded antiderivative values. It factors odd moments
through u + v. Accumulate a + b − c − c before rounding outward so
nearly opposite displacements preserve cancellation. If the exact
accumulator cannot span the exponents, use the interval sum of the
displacements. This fallback can give a wider result. Stop at the last
nonzero coefficient and round the final enclosure at the seed precision.
Intermediate calculations use 24 extra digits. Arithmetic limits,
including unrepresentable intermediate powers, can still give errors.

The [subinterval tests](tests/taylor_integrals.rs) cover every retained
power with integer antiderivatives, both orientations, close and nearly
opposite endpoints, signed remainders and the Arb exponential primitive.

```sh
cargo test --locked -p numkit-real --test taylor_integrals --test model_integral
```

### Compare panel widths on a Gaussian integral

Run the [example](examples/taylor_gaussian/main.rs) from the repository root.

```sh
cargo run --locked -p numkit-real --example taylor_gaussian
```

The [calculation](examples/taylor_gaussian/panels.rs) encloses the integral
of exp(−x²) from 0 to 1 with order 16 and 32 significant digits. It prints
each enclosure and its width. All panel endpoints are exact multiples of
1/8. Accumulate the panel integrals with outward interval addition.

| Method | Width w checked by the regression |
| --- | --- |
| One global model | 10⁻¹¹ < w < 10⁻¹⁰ |
| Same model restricted to eight panels | 10⁻¹¹ < w < 10⁻¹⁰ |
| Eight locally seeded models | 0 < w < 10⁻²⁴ |

A restricted integral scales the original error by each panel width.
Across all eight panels the widths sum to one, so the global remainder
contributes its original uncertainty again. Seeding each panel separately
reduces the maximum displacement from 1/2 to 1/16. This gives a new
remainder for each panel at the cost of eight model constructions.
The final row printed by the example reverses the local limits.

The [regression](tests/taylor_gaussian_integral.rs) checks all three
forward enclosures against a separate rational reference. Expanding the
integrand and integrating each monomial gives an alternating sum with
terms (−1)ᵏ/(k! (2k + 1)). On [0, 1] the next exponential term bounds
the pointwise truncation error with its sign. Partial sums through
k = 49 and k = 48 therefore bracket the integral from below and above.
The test also checks that reversing the limits negates the local enclosure.

```sh
cargo test --locked -p numkit-real --test taylor_gaussian_integral
```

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
- Integrate each power analytically over the requested interval.
  The fixed coefficient can be taken outside the integral, even when
  the weight vanishes by symmetry. Bound the integral of r(x) by
  multiplying the remainder interval by the signed width. This encloses
  the integral of the modelled function between the requested endpoints.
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
