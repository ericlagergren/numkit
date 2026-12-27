# Half-turn trigonometry and normalized sinc

With `alloc`, these [`Context` methods](../../crates/numkit/src/math/trig/half_turn.rs)
accept decimal operands and return `Decimal`. One half-turn is π radians.
Each result uses the context rounding mode and exponent limits.

| Method | Definition | Exact cases before rounding |
| --- | --- | --- |
| `tan_pi(x)` | tan(πx) | Integers, half-integers and odd quarter-integers |
| `sinc_pi(x)` | sin(πx)/(πx) | One at either zero, +0 at every other integer |
| `asin_pi(x)` | asin(x)/π | Signed zero and ±½ at ±1 |
| `acos_pi(x)` | acos(x)/π | Zero at +1, ½ at either zero and one at −1 |
| `atan_pi(x)` | atan(x)/π | Signed zero, ±¼ at ±1 and ±½ at ±∞ |
| `atan2_pi(y,x)` | atan2(y,x)/π | Axes, diagonals and infinite operands |

NaNs propagate, with signaling NaNs quieted and `INVALID_OPERATION`
raised. Infinite arguments to tangent and sinc are invalid. Both
inverse sine and inverse cosine require the closed domain [−1, 1].
An exact mathematical angle may still need rounding. At one digit,
for example, `atan_pi(1)` is 0.2 in half-even and 0.3 in half-up.

The [Cauchy distribution](cauchy.md) uses `atan2_pi` for both tails
and `tan_pi` for quantiles.

## Signs and poles

For tangent at an integer or half-integer, start with the sign of x
and reverse it when the integer part of |x| is odd. The result is
signed zero at an integer, signed infinity with `DIVISION_BY_ZERO` at
a half-integer. In particular, `tan_pi(1)` is −0 and `tan_pi(1.5)`
is −∞. The fractional part is extracted in decimal, before multiplying
by π. Folding it about ½ preserves the distance to each pole.

For the polar angle the sign is always that of y. On the horizontal
axis the magnitude is zero for nonnegative sign of x and one for
negative sign, including signed x zeros. On the vertical axis the
magnitude is ½. Equal nonzero magnitudes give ¼ or ¾ according to the
sign of x. A single infinite coordinate selects its axis. Two infinities
select a diagonal.

## Evaluation and work limits

The general path uses guard digits. It can still give the wrong last
digit for a difficult rounding. A private context starts at `p + 32`
significant digits for a request of p digits. A short result or one
close to a rounding boundary gets a second evaluation at twice the
working precision, capped at 99,900 digits. The existing
[half-turn sine and cosine](../../crates/numkit/src/math/extended.rs)
also limit their decimal input coefficients to 99,900 digits.
If the starting precision exceeds the cap, a kernel exhausts its
workspace, or both evaluations remain undecided, the result is quiet
NaN with `INSUFFICIENT_STORAGE`. Exact contexts require an exact case.
Only the selected result contributes flags to the caller.

* Near a vertical or horizontal axis, a diagonal, or a tangent of
  magnitude one, the side of the exact angle determines directed
  rounding when the deviation is below half the smaller spacing.
  Near a zero of an odd function, retain the argument's decimal
  exponent separately and use the linear term if the cubic correction
  lies beyond the guard digits.
* Near an endpoint of the inverse sine or cosine domain, evaluate
  `acos(1−d) = 2 asin(sqrt(d/2))`. The exact difference d keeps
  the small angle available even when 1−d would round to one.
* Near zero, `0 < 1 − sinc_pi(x) < 2x²`. Near a positive integer k,
  write `|x| = k + d`. The magnitude relative to `|d|/k` is
  `sinc_pi(d)/(1 + d/k)`. If `k|d| < 0.1`, the term d/k dominates
  the quadratic correction. For a sufficiently tiny displacement with
  an exact short quotient this selects the side of the boundary.

## Independent checks

The [generator](../../tools/half_turn.py) verifies exact input conversion
to 2048-bit MPFR and rounds the half-turn functions in both directions.
For sinc it encloses sin(π|x|) and π|x| separately, selecting denominator
bounds by the sign of the sine. Both endpoints must agree in libmpdec
for every rounding mode at 1, 7, 34 and 100 digits.
The [tests](../../crates/numkit/tests/half_turn.rs) also cover signed
zeros, poles, extreme exponent differences, narrow contexts and traps.

```sh
python3 -B tools/half_turn.py | diff - crates/numkit/tests/half_turn.txt
cargo test --locked --features alloc --test half_turn
```
