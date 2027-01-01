# Correct rounding of base-two decimal logarithms

With `alloc`, [`Context::log2_certified`](../../crates/numkit/src/math/certified_log/base/two.rs)
rounds log₂(x) using the caller's precision, exponent range and mode.
The other decimal logarithms and the fixed-base interval operations
retain their [existing contracts](certified-log.md).

## Exact cases

The [natural logarithm](certified-log.md#domain-and-exactness) and the
base-two logarithm have the same special values. Either zero gives
negative infinity without a flag. One gives positive zero, subject
to the context's exponent clamp.

If log₂(x) = a/b in lowest terms with b positive, then xᵇ = 2ᵃ.
Counting factors of two gives b times an integer equal to a, forcing
b = 1. Check for integer powers of two directly.

* A strictly positive decimal exponent would leave a factor of five.
* At exponent −e, the coefficient of any exact power of two must
  contain 5ᵉ. Since 5² > 10, e cannot exceed twice the input digit
  count. This test precedes any allocation depending on e.
* After removing fractional trailing zeros, a nonnegative power
  has exponent zero and a coefficient with exactly one set bit.
  A negative power 2⁻ᵏ has coefficient 5ᵏ and exponent −k.

Round the integer exponent once, including any midpoint or overflow.
An exact nonzero logarithm cannot be subnormal since the minimum
normal adjusted exponent is at most zero. An exact context accepts
integer answers and reports `INSUFFICIENT_STORAGE` for irrational ones.

## Directed bounds

For every remaining argument enclose ln(x) and ln(2) using floor and
ceiling in a wide exponent range. When 0.1 ≤ x < 10, the alignment
of x and one costs at most the supplied coefficient length plus one.
Take the exact difference d = x−1 and use `ln_1p_certified(d)` so
that a very small d can retain its exponent.

Write [L,H] for the magnitude interval of ln(x), reversing the
endpoints for x < 1, and [A,B] for the positive interval of ln(2).
The magnitude of log₂(x) is between L/B and H/A. Sign the numerators
before dividing in copies of the destination context. Require identical
representations and flags, including `INEXACT`, using the
[logarithm ratio check](../../crates/numkit/src/math/certified_log/base.rs).
The irrational result cannot equal a decimal rounding boundary.
As the positive-width logarithm enclosures shrink, both projections
eventually fall in the same rounding region if sufficient precision
is available.

Begin with 16 more significant digits than requested and double on
disagreement. The component logarithms refine within
`Context::MAX_PRECISION` and available storage. An unresolved component
or an out-of-range working precision gives a quiet NaN with
`INSUFFICIENT_STORAGE`. Intermediate flags stay local.

## Checks

The [Arb generator](../../tools/certified_log2.py) uses python-flint
0.9.0 at 360 decimal digits. The
[tests](../../crates/numkit/tests/certified_log2.rs) compare both
[reference bounds](../../crates/numkit/tests/certified_log2.txt) in all
ten modes. They cover adjacent arguments around a 34-digit midpoint,
1 ± 10⁻⁵⁰⁰⁰, sparse exponents, subnormals, traps and exact powers with
more than 4,096 coefficient digits.

```sh
python3 -B tools/certified_log2.py
cargo test --locked -p numkit --features alloc --test certified_log2
```
