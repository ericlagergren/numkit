# Binary normalized sinc

With `alloc`, [`binary::Context::sinc_pi`](../../crates/numkit/src/binary/float/math/trig/sinc.rs)
evaluates sin(πx)/(πx). `Float::sinc_pi` uses the default 53-bit
context. As for [decimal normalized sinc](../../crates/numkit/src/math/trig/half_turn.rs),
both signed zeros give one and every nonzero integer gives positive
zero. NaNs propagate and signaling NaNs and infinities raise
`INVALID_OPERATION`. At negative arguments the function is even.

## Reduction and enclosure

Use the same exact dyadic fractional part as `sin_pi`. For a noninteger
magnitude |x| = n + r with n integral and 0 < r < 1, let f = min(r, 1−r).
Reflection preserves the sine. Hence

```text
sinc_pi(x) = (−1)^n (f / |x|) sinc_pi(f).
```

Read parity from the bit at the units position. When the magnitude
is below one there is no need to construct the denominator of its
fraction. Otherwise the fractional part fits in the stored significand.
No multiple of π proportional to the argument is formed.

Let e be the exponent of the highest set bit and p the target precision.
If 2e + 4 ≤ −p, the alternating series gives

```text
0 < 1 − sinc_pi(x) < 2x² < 2^(2e+3) ≤ 2^(−p−1).
```

This is less than half the spacing immediately below one, even if
subnormal spacing applies. Round from strictly below one, retaining
the direction of the correction for tiny sparse inputs.

For the remaining arguments start with w = p+32 bits. At each
precision, use [directed Chudnovsky bounds](constants.md) for π/2 at
ceil(w/3)+1 decimal digits. Since 10 > 2³ this gives at least w
bits of fractional resolution. Convert each bound to binary in the
same direction, multiply by f, double and square outward to bound
z = (πf)². Form the alternating sum with positive term magnitudes

```text
a₀ = 1
aⱼ = aⱼ₋₁ z / ((2j)(2j+1)).
```

The ratio is at most π²/24 < 1/2, so the error lies strictly between
zero and the first omitted term with its sign. Compute terms outward
and subtract upper magnitudes at the lower endpoint and vice versa.
Once an upper term is below 2⁻ʷ, extend only the corresponding side
of the sum by that term. The geometric bound gives w terms as a
work budget per pass. Multiply outward by f and divide by the original
magnitude unless these cancel exactly.

## Rounding and limits

The strict endpoints are dyadic. The binary `near` helper perturbs
each inward by a power of two below its last bit and below a target
midpoint spacing, so no intervening rounding boundary is crossed.
Apply the sign before rounding. Accept only when both results and
their flags agree, including `INEXACT`. Tininess uses the magnitude
before rounding. Discard intermediate flags and double w on disagreement.

At noninteger dyadic x, exp(iπx) is a root of unity, so sin(πx) is
nonzero and algebraic. Division by πx gives a transcendental value
which cannot equal a binary rounding boundary. Close cases, especially
arguments adjacent to integers, can still need much more precision
than requested. An exact context on this path, exhaustion of the
binary precision or decimal constant budget, or a failed enclosure
returns quiet NaN with `INSUFFICIENT_STORAGE`. There is no general
bound on the number of extra bits needed here.

## Checks

The [generator](../../tools/binary_sinc.py) uses python-flint 0.9.0
and Arb's `sinc_pi` at 1,600 bits. It encloses each result strictly
between adjacent multiples of 2⁻⁸⁸⁰. The [tests](../../crates/numkit/tests/binary_sinc.rs)
round both [reference endpoints](../../crates/numkit/tests/binary_sinc.txt)
in all ten modes at 3, 24, 53, 113 and 256 bits. The 32 inputs include
values 2⁻²⁴⁰ away from 1 and 2⁶¹, along with half-integers and tiny
inputs. Additional checks cover both signs of zero, infinite and NaN
inputs, sparse exponents, traps and parity.

```sh
python3 -B tools/binary_sinc.py | diff -u crates/numkit/tests/binary_sinc.txt -
cargo test --locked --features alloc --test binary_sinc
```
