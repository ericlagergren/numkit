# Real dilogarithm at large binary exponents

For a regular input y with binary exponent e above 332192, write
|y| = u · 2^(e−1) with 1 ≤ u < 2. In the [standalone adapter](standalone-li2.inc)
the positive normalized copy keeps the original significand. If its
minimum bit length is q, the exact dyadic transfer of u needs shift
1−q. Require 1−q ≥ −143067, including when the source has many
trailing zeros. If this fails, retain the original transfer checks on y.

## Real inversion

Let L = ln(u) + (e−1) ln(2) and Z = Li₂(1) = π²/6. The
[real inversion formulas](../../../docs/math/polylog.md) give

```text
−Re Li₂(y) = L²/2 + c Z + Li₂(1/y),
c = −2 for y > 0 and c = 1 for y < 0.
```

For z = 1/y the power series has the sign of z, by positivity or
alternation. Its magnitude is strictly below |z|/(1−|z|) < 2|z|
≤ 2^(2−e). At p ≤ 128 decimal digits this is below 2^(−4p). Add
the latter bound only to the upper endpoint when y > 0 and subtract
it only from the lower endpoint when y < 0. The enclosed magnitude
is positive since L > (e−1)/2, Z < 2 and |Li₂(z)| < 1.

Compute ln(1) = 0 exactly. For the remaining positive quantities
the [certified logarithm](../../../docs/math/certified-log.md) and
[real dilogarithm](../../../docs/math/polylog.md) must return positive
normal values with exactly `INEXACT | ROUNDED`. Use floor and ceiling
for the two bounds, reversing directions on Z when c is negative.
All subsequent arithmetic uses exact rationals. In particular squaring
preserves the direction since both bounds on L are positive.

Use [the shared endpoint check](standalone-origin.inc) with negative
sign. Require equal binary results, the same nonzero ternary direction
and identical newly raised flags. Otherwise double p up to the
128-digit dilogarithm limit, then report unsupported. This leaves
the scalar precision limit in place and avoids shifting by e.

## Verification

The [generator](../../../tools/mpfr_li2.py) uses 320-bit Acb through
python-flint 0.9.0 directly on the complex dilogarithm at exact dyadics.
It locates the magnitude strictly between consecutive points spaced by
half an ulp at 144 bits. The [regression](regression.c) checks both signs,
u = 1 and 3/2, both sides of the exponent cutoff and the widest exponent.
The sign-dependent constants differ by 3Z, visible even at the widest
exponent with 144 bits. Test all five deterministic rounding modes in
place, including flags and ternary direction. Also raise the minimum
exponent to force a negative underflow.

At the widest exponent, take the next 143068-bit value above 3 · 2^(e−2).
This exercises shift −143067 in the normalized significand. Since
d Re Li₂(y)/dy = −ln(y−1)/y here, the magnitude changes by less than
2^62 · 2^(2−143068). Adding that to the upper end of the 144-bit bracket
still gives the same nearest 53-bit value and ternary direction.

A 143069-bit significand with no trailing zeros at the same exponent
exceeds both transfer windows. A 512-bit result at y = −3 · 2^(e−2)
also exceeds the available rounding accuracy. Both cases return the
standalone harness's unsupported status.

```sh
python3 -B tools/mpfr_li2.py | diff -u integrations/mpfr/upstream/standalone-li2-vectors.inc -
```
