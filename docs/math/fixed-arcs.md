# Inverse angles at fixed and runtime scales

The [const methods](../../crates/numkit/src/fixed/angles.rs) round
once and use no allocation. They cover the five signed `Fixed*`
widths, `Numeric`, `Compact64`, `Scaled96`, `Scaled128`, `Scaled256`
and `DotNetDecimal`. All accept a `Rounding` mode. Each result uses
the input type and its fixed scale or the finest fitting runtime scale
up to the preferred scale for exact values.

| Radians | Half-turns | Input domain | Range in radians |
| --- | --- | --- | --- |
| `checked_asin` | `checked_asin_pi` | [−1, 1] | [−π/2, π/2] |
| `checked_acos` | `checked_acos_pi` | [−1, 1] | [0, π] |
| `checked_atan` | `checked_atan_pi` | All finite values | (−π/2, π/2) |

The odd functions preserve the sign and scale of a zero input.
Both cosine inverses give positive zero at one. In half-turns,
the inverse sine at ±1 gives ±0.5, the inverse cosine at 0 and −1
gives 0.5 and 1 respectively and the inverse tangent at ±1 gives
±0.25. These exact outputs prefer the shortest nonnegative scale.
A domain error gives `ConversionError::NonFinite`. Overflow gives
`Range` and unresolved rounding gives `Inexact`.

## First-quadrant reduction

The [kernel](../../crates/numkit/src/interchange/transcendental/fixed_angle.rs)
compares decimal magnitudes with one before any approximation.
Set t = |x|. Use a grid of unit u = 10^−150 and floor operations,
including the [stored value of π](../../crates/numkit/src/elementary/constants.rs).
To compute atan(t) use legs (y, x) = (t, 1) when t < 1 and
(1, 1/t) otherwise. If t = m × 10^e ≥ 1 then e ≥ −76, so forming
the reciprocal requires at most 10^226 divided by m. For e > 150
take zero as its grid value. Each leg has error below u.

For asin(t) use legs (t, √((1−t)(1+t))). Exchange them for acos(t)
and reflect its result around π/2 for negative inputs. When t ≥ 0.1
the 77-digit coefficient fits exactly on the grid, so only the
integer square root loses a fraction of a unit. Below 0.1 the
derivative of √(1−t²) has magnitude below one, so even a truncated
input gives leg errors below 2u.

Put the smaller computed leg over the larger to obtain a slope
r ≤ 1. The larger is above 0.7, so perturbing both legs by 2u changes
this quotient by at most 4u/0.7. Including division and using
|atan′| ≤ 1 gives an angle error below 8u. This holds for either
choice of order, even if the true legs would have been swapped.
Use the complementary angle if needed.

Eight steps r ← r/(1+√(1+r²)) halve the angle each time. The
derivative on [0, 1] is at most 1/2. Each step adds less than 2u of
truncation from the root and division. The stored slope is now
at most 1/256 with error below 8u. The alternating expansion

```text
atan(r) = r − r³/3 + r⁵/5 − …
```

uses one truncated square and successive odd powers. Each power
loses less than 3u against the series at the stored argument, by
contraction by at least 65536 and at most 2u of new error. Each
term division loses less than u. After at most 32 multiplications
the stored power is zero since 2^−512 < u. The remaining tail is
smaller than the first omitted power, at most 3u. Thus 256 times
the reduced sum has error below 256 × (8 + 32 × 4 + 3)u.

The complement, reflection and optional division by π add less
than 10u of rounding error. Use radius 2^20 u. Every product on
this grid, including those in the small-argument branch, is below
10^302 and fits in 1024 bits. The endpoint magnitudes on the grid
are below 4 × 10^150 and fit in 512 bits. Outside the special cases
below, the smallest positive angle exceeds 10^−43 even in
half-turns. In particular the nearest available input below one
is no closer than 10^−77, so its inverse cosine exceeds 10^−39 radians.
Project each endpoint independently. Require agreement of sign,
coefficient and scale, or two overflows.

## Small arguments and limits

Write a for the adjusted exponent of t > 0. If a ≤ −43 then
0 < asin(t)−t < t³ and 0 < t−atan(t) < t³ by integrating the
derivatives. Here t³ < 10^(a−81). The original t and every fitting
grid point and midpoint nearby are multiples of 10^(a−78), since
a coefficient has at most 77 digits. Thus adding or subtracting
10^(a−81) in magnitude has the same rounding effect as the strict
correction, including at a power of ten.

For the odd functions in half-turns in this region, retain the
exponent a separately. Multiply the exact significand by
1+t²/6 for asin or 1−t²/3 for atan, then divide by π. The
omitted terms relative to t have magnitude below 2t⁴ < 2 × 10^−168
by comparison with a geometric series. The truncated square
has error below 3u. Factoring in the significand below ten, π and
the divisions costs less than 100u, covered by the same radius.

For acos(x)/π with a ≤ −84, the displacement from 1/2 is strictly
less than t and has the opposite sign to x. For atan(t)/π with
a ≥ 84, the result lies strictly below 1/2 by less than 1/t.
In both cases displace 1/2 by 10^−80 in the known direction before
applying any sign. The finest nearby fitting quantum is at least
10^−77. No rounding boundary can intervene.

## Verification

The [generator](../../tools/fixed_arcs.py) checks π with rational
bounds, then uses monotonicity and directed MPFR input and function
rounding. Both bounds must project to the same decimal representation
under each mode. The [tests](../../crates/numkit/tests/fixed_arcs.rs)
cover ±1 and their neighbors, ±1/2, both sides of the switches,
signed zero, overflow and runtime scales at both i32 limits.

```sh
python3 -B tools/fixed_arcs.py | diff - crates/numkit/tests/fixed_arcs.txt
cargo test --locked -p numkit --no-default-features --test fixed_arcs
```

## Two-argument angles

`y.checked_atan2(x, mode)` returns the principal angle of (x, y)
in [−π, π]. `y.checked_atan2_pi(x, mode)` returns that angle divided
by π. The inputs have the same type and can have different runtime
scales. The sign of the result follows y. All four signed origins
follow the first two rows below. Other exact axes and half-turn
diagonals also prefer the shortest nonnegative scale.

| Condition | Magnitude in radians | Magnitude in half-turns |
| --- | --- | --- |
| y = 0, sign of x positive | 0 | 0 |
| y = 0, sign of x negative | π | 1 |
| y ≠ 0, x = 0 | π/2 | 0.5 |
| 0 < x = \|y\| | π/4 | 0.25 |
| x = −\|y\| < 0 | 3π/4 | 0.75 |

For nonzero coordinates set d = adj(y) − adj(x) using 64-bit signed
arithmetic. Compare the adjusted exponents and exact significands,
then put the shorter leg over the longer. Integer division followed
by a decimal shift truncates this ratio once. A shift of 151 or more
places gives zero since the significand ratio is below ten. The
larger leg is exactly one and the smaller has error below u. The
first-quadrant bound above therefore applies, including reflection
for x < 0 and optional normalization.

At d ≥ 84 the normalized magnitude differs from 1/2 by less than
10^−83. It is above 1/2 precisely when x < 0. At d ≤ −84 with x < 0
it is strictly below one by less than 10^−83. Use the corresponding
one-sided witnesses with displacement 10^−80.

### Small positive-axis angles

For x > 0 and d ≤ −43 write t = |y|/x = q × 10^d where q is the
ratio of the significands, strictly between 0.1 and 10. Compute
the magnitude in units of 10^d. In half-turns the small-argument
branch above applies with factor 1−t²/3. Truncating q to the
ordinary grid adds at most u of input error. The 2^20 u radius
covers the quotient and factor errors.

In radians the displacement of atan(t) × 10^−d below q is positive
and less than 10^(2d+3) ≤ 10^−83. If m and L denote the coefficient
magnitude and its decimal digit count, the denominator of q divides
m_x × 10^max(0,L_y−L_x) < 10^77. In particular q is above 0.1 by
more than 10^−78, so both values remain above 0.1. All fitting
decimal boundaries and midpoints here belong to the grid of step
10^−78. Distinct grid points are farther from q than 10^−155 by
the denominator bound.

Divide m_y × 10^(165+L_x−L_y) by m_x exactly with remainder.
The dividend is below 10^242. The quotient Q = floor(10^165 q)
retains the complete boundary comparison.

- When the remainder is zero and Q is divisible by 10^87, q is
  on the grid. Use Q−1 as a strict witness below q.
- Off the grid at d ≤ −84 the displacement is less than 10^−165.
  The truncation of q also costs less than 10^−165, so Q gives
  the same rounding decision.
- Otherwise −83 ≤ d ≤ −43. Subtract the cubic correction
  q³ × 10^(165+2d)/3 from Q, truncating q first to 90 fractional
  digits. The cubed integer is below 10^273 and the power of ten
  in the divisor is at most 10^271. The error from the 90-place
  truncation is below 100 × 10^−90 × 10^79 < 1 unit. The alternating
  remainder is bounded by q⁵ × 10^(165+4d)/5 < 1 unit. Including
  both integer truncations gives a radius of four units.

Keep 100 fractional digits and a sticky bit to project each
magnitude. This retains its relation to every relevant boundary.

The [polar generator](../../tools/fixed_atan2.py) selects directed
input endpoints using the signs of the two partial derivatives
within each quadrant. The [tests](../../crates/numkit/tests/fixed_atan2.rs)
include a ratio q = (2.5 B + 2)/(B + 1) with B = 10^76. Its distance
above the midpoint 2.5 − 1/(2B) is only 1/(2B(B+1)). The correction
crosses that midpoint at d = −76 but stays above it at d = −77.

```sh
python3 -B tools/fixed_atan2.py | diff - crates/numkit/tests/fixed_atan2.txt
cargo test --locked -p numkit --no-default-features --test fixed_atan2
```
