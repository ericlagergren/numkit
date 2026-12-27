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

Orders range from 1 to 16, precision from 1 to 4,096 significant
digits and polynomial inputs from 0 to 65 coefficients. Decimal
arithmetic and point certification can impose further limits.

### Principal arctangent in radians

[`atan()`](src/taylor/arctangent.rs) keeps the original seed, order n
and precision. Let a be the midpoint of the constant coefficient of Y.
Use s = 1 for |a| ≤ 1 and s = a otherwise. For d = (Y − a)/s, substitute
the full model of d into the degree n Taylor polynomial of
f(t) = atan(a + s t) at t = 0. Evaluate f(0) with the validated
[point kernel](src/series/inverse.rs). The polynomial product rule
accounts for both the input remainder and each truncated product.

Write bₖ = k cₖ for the nonconstant coefficients cₖ. Comparing powers
in (1 + (a + s t)²) f′(t) = s gives b₀ = 0, b₁ = s/(1+a²) and

    bₖ₊₁ = −(2as bₖ + s² bₖ₋₁)/(1+a²).

For |a| > 1 divide numerator and denominator by a² symbolically and
use 1/a in the computation. This avoids squaring a large center.

For a rigorous error bound write f′ as s/(2i) times the difference
of the reciprocals of a − i + s t and a + i + s t. For z = a ± i
the exact remainder after n geometric terms of 1/(z + s t) is

    (−s t/z)ⁿ / (z + s t).

Since |s/z| ≤ 1, the derivative error is at most
|s| |t|ⁿ / √(1 + (a + s t)²). Integrating between 0 and d yields the
absolute error bound |s| |d|ⁿ⁺¹/(n+1). If s = a and the hull of 1
and 1 + d has a positive lower bound L, the factor |s| can be
replaced by 1/L when tighter. The hull includes every intermediate
1 + t. A possible crossing of zero, even due to rounding, leaves
the universal |s| factor in place. This finite identity also works
outside the convergence disk. Wide domains can give large errors
or exceed arithmetic limits in powers of the displacement.

The [arctangent tests](tests/taylor_arctangent.rs) use Arb values and
rational alternating sums, including signs, tiny offsets, nonlinear
inputs, centers of magnitude 10⁸⁰ and 10⁸⁰⁰ and a zero crossing.

```sh
cargo test --locked -p numkit-real --test taylor_arctangent
```

### Other model tests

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
