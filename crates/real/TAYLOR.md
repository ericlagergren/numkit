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
- For sine and cosine in radians, `sin_cos()` returns two models
  sharing the input seed. Call `sin()` or `cos()` for just one result.
  The [paired recurrence](src/taylor/trigonometric.rs) chooses a
  midpoint a of the constant coefficient of Y and sets D = Y − a.
  Enclose (s₀, c₀) = (sin a, cos a) once. Starting with these constants,
  replace (s, c) simultaneously by (s₀ + D c / k, c₀ − D s / k) for
  k descending from n to 1. Since the derivative of (sin, cos) is
  (cos, −sin), this evaluates the two Taylor polynomials through degree n.
  Each product carries all discarded powers and errors, and division
  scales the retained coefficients and the remainder together.
  Every higher derivative of either function lies in [−1, 1]. For each
  model add [−1, 1] D^(n+1)/(n+1)! to the remainder by Taylor's theorem,
  using the full range of D including input error. The center evaluation
  and final power bound use 24 extra digits. The center must reduce to
  magnitude at most 1/2 within 32 halvings. Arithmetic limits still apply.
- The same recurrence handles `sinh_cosh()`, `sinh()` and `cosh()`.
  Use the derivative map (s, c) ↦ (c, s), adding the scaled sine term
  to c₀. The derivatives of order m = n + 1 are (sinh, cosh) for even m
  and (cosh, sinh) for odd m. Bound each derivative on the hull of a and
  the full range of Y. Sinh increases throughout the hull. Cosh has its
  minimum at zero if the hull includes zero. Enclose the endpoint values
  and include one in the cosh enclosure in that case. This covers every
  possible Lagrange point, even if the uniform input error shifts the
  whole image to one side of a. Multiply each derivative bound by
  D^m/m! and add it to the corresponding uniform remainder.
  The paired point kernel is used once at a and once at each distinct
  remaining endpoint. All these points must reduce within 32 halvings.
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

The [trigonometric tests](tests/taylor_trigonometric.rs) check all 16
orders against the derivative cycle at zero. They use the real-axis
[Acb values](tests/complex_functions.txt) for direct and nonlinear inputs
and the [Arb sine reference](tests/reference-v1.txt) at 2³¹. Further
checks include cancellation of the linear term in sin(x) − x, the
identity sin²(x) + cos²(x) = 1, integration, a rounded constant
coefficient and failure above the reduction limit.

```sh
cargo test --locked -p numkit-real --test taylor_trigonometric
```

The [hyperbolic tests](tests/taylor_hyperbolic.rs) use the imaginary
axis of the same Acb fixture, since sin(ik) = i sinh(k) and cos(ik) =
cosh(k). They check the coefficient and remainder signs, nonlinear
substitution, cosh²(x) − sinh²(x), integration and the reduction limit
on the derivative hull. A separate unit test shifts a singleton across
zero to check the minimum of cosh between equal endpoint values.

```sh
cargo test --locked -p numkit-real --test taylor_hyperbolic
```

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
