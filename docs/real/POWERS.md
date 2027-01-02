# Powers and logarithms on points and sets

For a [lazy point](../../crates/numkit/src/real/mod.rs), `x.pow(y)` requires
x > 0. The evaluator checks both children before using special cases,
including zero exponents and unit bases. Use `x.powi(m)`, `x.nth_root(n)`
or `x.pow_ratio(m, n)` for the [domains that admit negative inputs](README.md#powers-and-roots).

When y is rational, write it as m/q in lowest terms. If x is a positive
rational, x^(m/q) is rational exactly when every prime exponent in x is
divisible by q. The evaluator checks the exponents of 2 and 5 with the
radix scale still symbolic. It tests the remaining coprime numerator and
denominator separately. A nontrivial qth root is at least 2, which excludes
q at least as large as the stored integer's bit length. For large feasible
degrees, integer search verifies each trial power against the stored value
and stops multiplying as soon as it exceeds that limit.

The evaluator multiplies and reduces exponents of nested positive powers
without expanding the inner power. For an exact root, it takes a reciprocal
before projection when m is negative, then raises the result with outward
squaring and multiplication. A pure radix power keeps the final scale
symbolic. Other powers store working-precision significands and charge one
reduction per remaining bit of |m|. These checks extend the domain and
algebraic evidence from [#1189](https://github.com/ericlagergren/numkit/pull/1189)
and avoid the dense polynomial expansion discussed in
[#1156](https://github.com/ericlagergren/numkit/pull/1156).

Exact probes expand radix shifts and arithmetic products only within a
size allowance derived from stored coefficients and pass precision. When
there is no exact root proof, a native directed root can supply bounds
for the same arbitrary-precision numerator loop. The general path uses exp(y ln(x)), with the reassociated operands when
their exponents have been combined. An unlimited context can return an
arithmetic error when the result requires an approximation. Equality
of arbitrary transcendental expressions can remain undecided.

`x.log(b)` requires x > 0, b > 0 and b ≠ 1. For positive rational leaves
the evaluator compares the exponents of 2 and 5 separately, then tests
the residual numerators and denominators for a common power. This can
prove a rational result without expanding a large radix exponent.
Otherwise evaluate ln(x)/ln(b). A proven domain violation gives
`RealError::Domain`. A coarse denominator enclosing zero can require
refinement. The same evaluator caches shared nodes and counts series
terms and reductions across passes.

## Measurements

The [measured methods](../../crates/numkit/src/real/sets/powers.rs) enclose independent real
inputs. A measurement with no values yields `SetImage::Empty`. A
nonempty product of measurements with no valid tuple gives
`SetImage::Undefined`. When some but not all tuples are valid, every
valid output belongs to the reported partial image.

Each method rounds input endpoints outward at the requested significant
precision. The natural logarithm and exponential increase, so it suffices
to enclose their values at the appropriate endpoints. The directed
[interval kernels](../../crates/numkit/src/interval.rs) use
`Context::ln_certified` and `Context::exp_certified`, with directed rounding.
Overflow or failure to decide the rounding
of a required endpoint can yield `RealError::Arithmetic`. Composed
bounds include intermediate rounding and can be wider than a final
single rounding. A pole admitted by rounding alone gives
`RealError::Unresolved`. Retry the original measurement at higher
precision.

### Approaching a zero argument

When x contains zero and positive values, ln(x) extends down to −∞.
Its upper bound H is the upward-rounded logarithm of the largest x.
For powers, consider the range of y ln(x) before applying exp.

- For y = 0 the result is one on all positive inputs.
- If y contains both signs, the product extends in both directions.
  The closed power enclosure is [0, +∞).
- For nonnegative y with some positive values, the product extends
  down to −∞. Its finite upper bound comes from the maximum of yH.
  Apply exp upward there and use zero at the lower end.
- For nonpositive y with some negative values, the product extends
  up to +∞. Its lower bound comes from the minimum of yH. Multiplying
  by a nonpositive exponent reverses the inequality, so rounding H
  upward still yields a valid lower bound.

### Approaching a zero or unit base

For the logarithm, split the denominator ln(b) into strictly negative
and strictly positive portions. A positive divisor interval can approach
zero. Its upper end can be unbounded when reflecting a negative ray.
To minimize the quotient, take the smallest numerator and divide by
the nearest divisor for a negative numerator or the farthest otherwise.
To maximize, use the largest numerator and divide by the nearest
divisor for a positive numerator or the farthest otherwise.

A numerator unbounded below gives a missing lower endpoint. A finite
nonzero numerator divided by a divisor approaching zero gives a missing
endpoint in the direction of its sign. As the divisor tends to +∞,
a fixed finite numerator gives the limit zero. Reflect a negative
divisor interval, apply these rules and negate the quotient bounds.
When both denominator signs occur, keep the two rays separate if their
rounded endpoints leave a gap. Otherwise their hull covers the line.
An identically zero numerator gives only zero.

## Evidence

[Tests](../../crates/numkit/tests/real/powers.rs) compare 40 [Arb references](../../crates/numkit/tests/real/powers.txt)
on lazy points at 50 absolute places and measured inputs at 8 and 40
significant digits. Exact powers of two give additional witnesses in
225 rectangles per binary operation. For x = 2ⁱ and b = 2ʲ with j ≠ 0,
the exact logarithm is i/j. With integral y the power is 2ⁱʸ.
Other cases include a ball crossing one, a pole introduced by rounding,
an empty operand, precision and work limits and tiny positive inputs.

[Rational power tests](../../crates/numkit/tests/real/rational_power.rs)
use integer inequalities to check both endpoint radices. They cover
literal, padded and arithmetic exponents around the signed and unsigned
index limits, perfect roots and near misses, exact exponents that cancel
through a nested power, below-range positive results and domain errors.

Regenerate the fixture with python-flint 0.9.0 and FLINT 3.6.0. The
[generator](../../tools/real/powers.py) uses exact rational inputs and 640-bit
Arb operations, then rounds the binary endpoints outward to 140
decimal places.

```sh
python3 -B tools/real/powers.py | diff - crates/numkit/tests/real/powers.txt
cargo test --locked --features real,solve --test real powers::
```
