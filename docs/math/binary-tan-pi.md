# Binary tangent in half-turns

With `alloc`, [`binary::Context::tan_pi`](../../crates/numkit/src/binary/float/math/trig/tangent.rs)
computes tan(πx) in the caller's rounding mode. `Float::tan_pi` uses
the default 53-bit context. As for [decimal half-turns](half-turn.md),
infinities signal invalid operation and NaNs propagate, quieting
signaling inputs and raising `INVALID_OPERATION` for them.

## Exact reduction

Write |x| = n + r with 0 ≤ r < 1. Read the parity of n from the units
bit. Extract r from the stored fractional bits, retaining x's exponent
when |x| < 1. No dense shift proportional to a sparse exponent is needed.

* At r = 0 return signed zero. At r = 1/2 return signed infinity
  and raise `DIVISION_BY_ZERO`. In both cases start with the sign
  of x and reverse it when n is odd.
* Otherwise the result is negative exactly when x is negative XOR
  r > 1/2. Reflect to f = min(r,1−r). At f = 1/4 the magnitude is
  exactly one. If f > 1/4, replace f by 1/2−f and take a reciprocal
  of the resulting tangent.

These cover every rational result. For finite rational y = tan(πx),
the root of unity exp(2πix) = (1+iy)/(1−iy) has rational real and
imaginary parts. Its order is a power of two since x is dyadic. An
order of at least eight would give a primitive eighth root by taking
a power, impossible since its real part is ±√2/2. Thus 4x is integral.

## Positive bounds

Let t = πf, so 0 < t < π/4. Use the same directed π and alternating
[series enclosure](binary-sinc.md) as normalized sinc for sin(t)/t.
For cos(t), the magnitude of term j is the previous magnitude times
t²/((2j)(2j−1)). The ratio is below π²/32 < 1/2, so the same signed
first-omitted-term bound applies. Multiply the sinc interval by the
positive angle interval, then divide by the positive cosine interval
outward, exchanging the denominator endpoints. If a reciprocal is
needed, exchange endpoints again and divide one by each outward.

For a sparse tiny f, let a be its highest set bit exponent and w the
working precision. If 2a+6 ≤ −w, then t < 2^(a+3) and

```text
1 < tan(t)/t < 1/(1−t²/2) < 1 + t² < 1 + 2^(−w).
```

Here tan(t) > t by integration of 1+tan²(t), while sin(t) < t and
cos(t) > 1−t²/2. Compute π times f scaled by 2^(−a), keeping the
argument in [1,2). One step up from the upper endpoint covers the
relative correction since the spacing at a normal w-bit number b is
greater than b·2^(−w). Apply the saved exponent after any reciprocal,
with its sign reversed for the reciprocal.

Use the [same final projection as sinc](binary-sinc.md#rounding-and-limits).
All nonexact results are irrational and hence distinct from binary
rounding boundaries. An exact context for such an input or failure
to resolve the bounds gives quiet NaN and `INSUFFICIENT_STORAGE`.

## Checks

The [generator](../../tools/binary_tan_pi.py) uses python-flint 0.9.0
and Arb's `tan_pi`. It encloses each value strictly between two adjacent
dyadics at 421 significant bits. The [tests](../../crates/numkit/tests/binary_tan_pi.rs)
round the [independent endpoints](../../crates/numkit/tests/binary_tan_pi.txt)
in all ten modes at 3, 24, 53, 113 and 256 bits. They cover both sides
of poles at a distance of 2⁻⁴⁰⁹⁶, arguments close to a quarter turn,
the tiny-angle transition, underflow, overflow and sparse exponents.
Exact cases also check parity of large integers, traps and signed zeros.

```sh
python3 -B tools/binary_tan_pi.py | diff -u crates/numkit/tests/binary_tan_pi.txt -
cargo test --locked -p numkit --features alloc --test binary_tan_pi --test binary_sinc
```
