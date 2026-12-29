# Powers and logarithms on points and sets

For a [lazy point](../../crates/numkit/src/real/mod.rs), evaluate xʸ as exp(y ln(x)) and
logarithm to base b as ln(x)/ln(b). Require x > 0 for both operations.
A logarithm also requires b > 0 and b ≠ 1. These expressions use the
existing graph, shared node cache and series budget. They inherit the
limits of 64 square roots for logarithm reduction and 32 halvings for
the exponential. A proven domain error gives `RealError::Domain`.
A coarse denominator enclosing zero can require refinement.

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
`Context::ln_certified` and `Context::exp_certified` within the
context’s precision and storage capacity. Overflow or failure to decide the rounding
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

Regenerate the fixture with python-flint 0.9.0 and FLINT 3.6.0. The
[generator](../../tools/real/powers.py) uses exact rational inputs and 640-bit
Arb operations, then rounds the binary endpoints outward to 140
decimal places.

```sh
python3 -B tools/real/powers.py | diff - crates/numkit/tests/real/powers.txt
cargo test --locked --features alloc --test real powers::
```
