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
- For `Y.recip()`, require the full range of Y including its remainder
  to exclude zero. A singleton zero gives `RealError::Domain`. If the
  enclosure contains zero and other values, return `RealError::Unresolved`.
  Choose a at the midpoint of the constant coefficient when this point
  belongs to the certified range. Otherwise use the midpoint of the
  range, ensuring that a is nonzero. Put D = (a − Y)/a. The finite
  identity 1/Y = (1 + D + … + Dⁿ)/a + D^(n+1)/Y holds for either sign
  and for any magnitude of D. Use Horner products with their complete
  errors and divide the coefficients and remainder together. Bound the
  last term directly from the original range with 24 extra digits and
  add it to the uniform remainder. Even powers of D preserve their
  nonnegative sign. Large displacements can give wide results or exceed
  arithmetic limits. For `X.div(&Y)`, require a shared seed and use the
  product rule on X and the reciprocal model. The [quotient tests](tests/taylor_quotient.rs)
  check 3,024 exact grid witnesses by cross multiplication, a geometric
  ratio of magnitude two, signed errors and cancellation in Y/Y − 1.
- For an integer power `Y.powi(e)`, use the constant one for e = 0,
  including at Y = 0. For negative e, first enclose the reciprocal on
  the whole seed domain, with the same zero and error rules as above.
  Take the unsigned magnitude so that the minimum signed exponent is
  representable. Start with the base at the leading one bit. For each
  further bit b, square the accumulated model and multiply once more
  by the base if b = 1. The exponent represented by the prefix changes
  from j to 2j + b. Each product keeps low coefficients and propagates
  all its remainder terms. No truncation is applied to the exponent.
  For `i32::MIN` there are 31 squarings. Every other nonzero exponent
  needs at most 30 squarings and 30 additional products. A negative
  power also uses at most n products for the reciprocal. Arithmetic
  limits still apply, and repeated multiplication can widen enclosures.
  The [power tests](tests/taylor_quotient.rs) cover both signed extremes,
  shifted high powers, cancellation, zero crossing and 2,688 exact samples.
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
