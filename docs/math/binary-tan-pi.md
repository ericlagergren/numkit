# Binary sine, cosine and tangent in half-turns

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

## Sine and cosine

[`binary::Context::sin_pi` and `cos_pi`](../../crates/numkit/src/binary/float/math/trig.rs)
use the same integer parity and exact fractional part. At an integer,
sine returns zero with the sign of x and cosine returns (−1)^n.
At a half-integer, cosine returns positive zero and sine returns
(−1)^n times the sign of x. Elsewhere the signs start with (−1)^n.
Reverse sine for x < 0 and cosine for r > 1/2. Reflect r to f as
above, swapping sine with cosine on reflection around 1/4.

For 0 < f ≤ 1/4, bound cos(t) or multiply the directed bounds for
sin(t)/t by those for t. Both term ratios remain below 1/2 at the
closed endpoint. For a sparse input with 2a+6 ≤ −w, the bounds are

```text
1 − 2^(−w) < 1 − t² < cos(t) < 1,
1 − 2^(−w) < 1 − t² < sin(t)/t < 1.
```

For cosine, test the inequality at destination precision p. When
2a+6 ≤ −p, the correction 1 − cos(t) is less than t²/2 and lies
below half the spacing immediately below one. Round with the
direction of the correction retained. For sine, test 2a+6 ≤ −w and
normalize f by 2^(−a) before computing the two bounds for πf.
Step down once from the lower bound b and restore both exponents.
The spacing below a normal b in this range is at least b·2^(−w),
including equality at powers of two. Simply rounding πf would miss
inputs where the cubic correction crosses a rounding boundary.
If the projections differ, refining w eventually selects the full
series or reaches the [work limit](binary-sinc.md#rounding-and-limits).

To see that the remaining results are irrational, let z = exp(iπx).
Both 2cos(πx) = z + 1/z and 2sin(πx) = (z − 1/z)/i are algebraic
integers since z and i are roots of unity. A rational algebraic
integer is integral. Away from the axes, the only possible rational
values for sine or cosine would be ±1/2, which require a factor of
three in the reduced denominator of x. Dyadic inputs exclude these.
The same strict endpoint projection and failure rules as for tangent
therefore apply.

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

The [sine and cosine generator](../../tools/binary_sin_cos_pi.py)
checks that directed MPFR 4.2 bounds at 2,048 bits and independent
Arb balls at 2,400 bits fit strictly within each pair of adjacent
440-bit [dyadics](../../crates/numkit/tests/binary_sin_cos_pi.txt).
The [tests](../../crates/numkit/tests/binary_sin_cos_pi.rs) compare
results and flags for 100 inputs in all ten modes at 2, 8, 24, 53,
113 and 257 bits. Inputs include both sides of grid points and
midpoints after applying the function, reflected cosines, and the
sparse transition. Additional tests check a tiny result that rounds
up to the smallest normal, signed zeros, exact axes and traps.

```sh
python3 -B tools/binary_sin_cos_pi.py | diff -u crates/numkit/tests/binary_sin_cos_pi.txt -
cargo test --locked -p numkit --features alloc --test binary_sin_cos_pi
```
