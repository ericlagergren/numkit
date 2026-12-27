# Principal inverse tangents of complex decimals

The [context methods](../../crates/numkit/src/pairs/decimal/functions/inverse.rs)
take finite components and return angles in radians. On a cut the sign
of the zero component chooses the side.

| Function | Poles | Cut input | Component on the cut |
| --- | --- | --- | --- |
| `atanh_with` | ±1 | x ± 0i with abs(x) > 1 | Imaginary ±π/2 |
| `atan_with` | ±i | ±0 + iy with abs(y) > 1 | Real ±π/2 |

Poles return `DivisionByZero` before updating the context. At the origin
both components keep their zero signs. Scalar real and imaginary cases
within the cuts use the corresponding scalar inverse functions directly.

## Evaluation

For z = x + iy put a = |x|, r = hypot(1−a, y) and s = hypot(1+a, y).
The magnitude of the real part of atanh(z) is

    (ln(s) − ln(r))/2 = log1p(4a/r²)/4.

For r < 1/2 use the first form. The logarithms are well separated and
the squared ratio might overflow. Elsewhere use the second form with two
successive divisions by r. Restore the sign of x before rounding.
The imaginary component is

    atan2(2y, (1−a)(1+a) − y²)/2.

At a = 1 divide both arguments by |y| first. Omit the square when its
exponent puts it below the working precision of the product. At radii
more than three decades beyond the working digit count, use x/|z|² and
signed π/2. Dividing by the largest coordinate last avoids squaring it.
Swapping the input and output coordinates gives atan(z) by conjugation
and a quarter turn.

Composite cases start with 24 guard digits. If d is the largest absolute
adjusted exponent of either nonzero coordinate, allow another 2 min(d, 256)
digits for relative quadratic corrections. The precision cap and scalar
work limits still apply. The [complex decimal](complex-decimal.md) rules
for rounding and flags apply. A correction beyond the guard digits can
change the last digit, particularly for directed modes. For example, at
z = t + it the first corrections to the two components of atanh(z) are
−2t³/3 and +2t³/3. For t = 10⁻²⁴⁵ they affect rounding even at seven
digits. The [directed tests](../../crates/numkit/tests/complex_decimal_tangents.rs)
check this case and the corresponding large real cut. At still smaller
t the 536-digit guard cap can lose the correction.

## Checks

The [reference generator](../../tools/complex_decimal_tangents.py) uses
gmpy2 2.3.2 and GNU MPC 1.4.1 at 3,072 and 4,096 bits. Shortening the
reference to 100 significant decimal digits with `ROUND_05UP` retains the
side of a rounding boundary for the shorter test precisions. These are
numerical comparisons. They do not establish universal correct rounding.

```sh
python3 tools/complex_decimal_tangents.py | diff -u crates/numkit/tests/complex_decimal_tangents.txt -
cargo test --locked --features alloc --test complex_decimal_tangents
```
