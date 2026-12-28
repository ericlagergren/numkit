# Checked logarithms at fixed and runtime scales

The five signed `Fixed*` widths, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal` provide const
[`checked_log2p1(mode)` and `checked_log10p1(mode)`](../../crates/numkit/src/fixed/shifted_logs.rs).
They round log₂(1+x) and log₁₀(1+x) once at the destination, without
allocation. Both preserve the sign and scale of zero. For other exact
results runtime formats prefer scale zero. Inexact answers use the
finest scale whose rounded coefficient fits.

An input of −1 gives `ConversionError::DivisionByZero`. Any smaller
input gives `NonFinite`. Overflow gives `Range`. A rounding decision
that the fixed workspace cannot resolve gives `Inexact`.

## Shifted arguments

The [integer kernel](../../crates/numkit/src/interchange/transcendental/power/shifted_log.rs)
uses the exact coefficient and keeps the exponent separate. For
|x| ≥ 0.01, let x have adjusted exponent a and stored exponent e.

- If e ≤ 0, then e ≥ −78. Form 1+x exactly using at most 79 digits
  in 512 bits. For a coefficient M at exponent e, the value is a
  power of ten precisely when M is. It is a power of two precisely
  when dividing M by 5^(−e) gives an integral power of two.
- If e > 0 then x is a positive multiple of ten. Adding one leaves
  the decade unchanged and gives an odd integer ending in 1, excluding
  both bases. For a < 280 retain the full integer of at most 280 digits
  in 1,024 bits, including through logarithm reduction. For a ≥ 280 use
  ln x with a positive uncertainty smaller than 1/x ≤ 10^−280.
- For x = 10^a and a ≥ 90, the shifted decimal logarithm lies strictly
  above a by less than 10^−90. Use a + 10^−80 on the same side. Every
  fitting integer of this size has spacing greater than 10^−77, and
  coarse quanta preserve any midpoint direction.

A rational logarithm of a rational in either base must be integral.
Indeed, both bases have exactly one factor of two, so the reduced
logarithm's denominator must divide one. This resolves all possible
exact values and midpoint ties.

## Bounds

Use the [power workspace](../power.md#bounds-for-the-two-working-precisions)
with unit 2^−960. The shifted argument's adjusted exponent has magnitude
at most 2^31 + 76. The ln 10 error is below 8,192 units, so the absolute
logarithm error including mantissa reduction is below 2^46 units.
The remote displacement adds less than 2^34. The quotient has magnitude
below 2^33. Dividing by a base logarithm above 0.69 with error below
8,192 units, including truncation, leaves the error below 2^53 units.
Products leading into division fit in 2,048 bits.

For 0 < |x| < 0.01 set t = |x| and p = t × 10^−a. Compute the magnitude
of ln(1+x) divided by 10^a as

```text
p (1 − s t / 2 + t² / 3 − s t³ / 4 + …),    s = sign(x).
```

The error of p is below one unit. The error of t derived from p is
below two, including when a ≤ −291 and the scaled quotient is zero.
The partial derivatives of the normalized series in p and t have
magnitudes below 2 and 11 by comparison with 1/(1−t) and p/(1−t)².
Each stored power contracts by at least a factor of 100, so at most
163 terms are needed. Multiplication and division truncations cost
less than three units per term including propagated error. When the
integer power vanishes the remaining exact tail at those arguments
is below three units. With base conversion, the normalized quotient
has magnitude below 16 and error below 2^20 units.

Transfer both endpoints with 100 fractional mantissa digits and a
sticky bit. Require matching coefficients, scales and signs, or
overflow at both ends. On a fixed grid rounding is monotone. If two
magnitudes select the same finest grid, the smaller already exceeded
every finer grid and the larger still fits the chosen one.

## Verification

The [reference generator](../../tools/fixed_logs.py) uses exact
rational checks and directed MPFR 4.2 evaluations at 2,048 bits.
Both endpoints must agree under libmpdec at the destination scale.
The [tests](../../crates/numkit/tests/fixed_logs.rs) include near-pole
values, both workspace transitions, the widest coefficient and the
full signed scale range in all ten modes.

```sh
python3 -B tools/fixed_logs.py | diff - crates/numkit/tests/fixed_logs.txt
cargo test --locked -p numkit --no-default-features --test fixed_logs
```
