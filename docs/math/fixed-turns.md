# Checked half-turns at fixed and runtime scales

The [half-turn methods](../../crates/numkit/src/fixed/angles.rs)
on the five signed `Fixed*` widths, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal` are const and use no
allocation. They round once, choosing the finest fitting runtime
scale for inexact results.

| Method | Value | Exact axes |
| --- | --- | --- |
| `checked_sin_pi(mode)` | sin(πx) | Signed zero at integers, ±1 at odd half-integers |
| `checked_cos_pi(mode)` | cos(πx) | ±1 at integers, positive zero at odd half-integers |
| `checked_tan_pi(mode)` | tan(πx) | Signed zero at integers, ±1 at odd quarter-integers |

Sine and tangent preserve the sign and scale of a zero input. Other
exact results prefer scale zero on runtime formats. At integers, a
sine zero has the input sign. Tangent reverses that sign at odd
integers. A pole of tangent gives `ConversionError::DivisionByZero`.
Overflow gives `Range`. If the bounded workspace cannot decide
rounding the methods give `Inexact`.

See also [inverse angles](fixed-arcs.md) for radians and half-turns.

## Exact reduction

The [reduction](../../crates/numkit/src/interchange/transcendental/power/turns.rs)
splits |x| = n/2 + d with |d| ≤ 1/4. Use integer parity directly for
nonnegative input exponents and take d = |x| below 0.1. Otherwise
x has at most 77 fractional places. Divide twice the input magnitude
coefficient by the decimal unit at that scale. The nearest multiple of
one half and the signed remainder follow exactly from this quotient
and residue. Retain n modulo four and break ties toward zero.

Niven's theorem restricts rational values of sine and cosine to
0, ±1 and ±1/2 at rational multiples of π. The half-magnitude
values require a factor of three in the reduced denominator of x.
For rational tangent, cos(2πx) is also rational. Its half-magnitude
values correspond to irrational slopes, leaving only 0 and ±1 as
finite rational tangent values. Thus the axes and odd tangent
quarters resolve all possible exact results and midpoint ties.

## Rounding bounds

For nonzero d, let a be its adjusted decimal exponent and put
p = π|d| × 10^−a, t = p × 10^a, z = t². Use the existing power
workspace with unit 2^−960. The [circle constant](../../crates/numkit/src/elementary/constants.rs)
has absolute error below 10^−150. Truncate it to the binary grid and
multiply by the exact normalized decimal distance below ten. Including
the division truncation, the error of p is below 2 × 10^−149.
Because a ≤ −1, computing t and then z costs less than 5 × 10^−150
in z, including the two grid truncations. At a ≤ −291 the integer
representation of t is zero since 32 × 2^960 < 10^291.

Evaluate the normalized sine S and cosine C together.

```text
S = sin(t) × 10^−a = p (1 − z/3! + z²/5! − …)
C = cos(t)          =    1 − z/2! + z²/4! − …
```

On 0 ≤ p ≤ 32 and 0 ≤ z ≤ 1 the partial derivatives in p and z
are bounded in magnitude by 3 and 96 respectively, by comparison
with the exponential series. Each term after the first contracts by
a factor less than 1/2. Truncating a product then dividing by an
integer gives one downward rounding. Each stored term therefore has
error below two working units relative to the series at the computed
inputs. The first terms are below 2^965 working units, so after at
most 965 steps both stored terms vanish. The remaining tails at those
inputs, including the first omitted terms, are below four units each.
The total error of either component is below 10^−147.

For 0 < t ≤ π/4 the cosine is at least 1/√2. The sine bound
sin(t) ≥ 2t/π gives S ≥ 2. Use S/C at exponent a or C/S at exponent
−a, with signs from the quadrant. Both denominators exceed 0.7 on
the working grid. Each quotient has magnitude below 46, so its error
is below 10^−145 including division. Use 2^492 working units of error
for every component. Transfer 100 fractional digits and a sticky
bit. Require both endpoints to round to the same sign, coefficient
and scale or both to overflow.

Where the requested magnitude is C and a ≤ −43, use instead
0 < 1−C < t²/2 < 5 × 10^−84. The value 1 − 10^−80 is on the same
side of one and within the same open rounding cell, since any
fitting quantum near one is at least 10^−77. This preserves directed
rounding even when t² would vanish on the working grid.

## Verification

The [generator](../../tools/fixed_turns.py) verifies the circle
constant with exact alternating bounds on Machin's formula. It then
checks that both directed MPFR inputs lie between the same pair of
axes before using monotonicity and directed evaluations. The
[tests](../../crates/numkit/tests/fixed_turns.rs) include exact axes,
both neighbors of poles, a large integer quotient, signed zero and
full runtime scales in all ten modes.

```sh
python3 -B tools/fixed_turns.py | diff - crates/numkit/tests/fixed_turns.txt
cargo test --locked -p numkit --no-default-features --test fixed_turns
```

## Normalized sinc

`checked_sinc_pi(mode)` rounds sin(πx)/(πx) on the same eleven
formats. At either zero it gives one rounded to the destination.
Nonzero integers give positive zero at preferred scale zero. For
other inputs, sin(πx) is a nonzero algebraic number because x is
rational. The transcendence of π excludes any further rational
results or midpoint ties. The operation reports `Range` on overflow
and `Inexact` if the endpoints do not settle rounding.

Use even symmetry and the same exact reduction |x| = n/2 + d.
Let b be the adjusted decimal exponent of |x|. For b ≤ −43 and
nonzero x, 0 < 1 − sinc(x) < 2x² by the alternating series.
Use the same displacement below one as for cosine. For odd n use
the cosine numerator divided by π|x| × 10^−b, carrying exponent −b
separately. The denominator exceeds three and has error below
2 × 10^−149. This fits the existing quotient error allowance.

For even n and nonzero d, set a = adjusted(d). Compute

```text
|sinc(x)| = sinc(d) × (|d| × 10^−a)/(|x| × 10^−b) × 10^(a−b).
```

The ratio of decimal mantissas lies between 0.1 and 10. Form the
numerator and denominator with at most 155 digits each in 1,024
bits. A double-width product and integer division round the product
with sinc(d) down by less than one working unit. Evaluate sinc(d)
by starting the sine series at exactly one, leaving all uncertainty
in π in the quadratic and higher terms. The usual error allowance
covers this operation as well.

When a ≤ −33 the error in t = π|d| is below 3 × 10^−182, and
t < 32 × 10^−33. The error in z is below 2 × 10^−213, including
truncation. The derivative of sinc(d) as a series in z has magnitude
below three. With the term and tail bounds above and the mantissa
ratio below ten, the error is below 10^−211. Use 2^300 working
units here to retain the correction at the closest integer neighbors.
For example, at h = 10^−76, |sinc(1±h)| starts with h ∓ h².
The next term (1−π²/6)h³ moves the result just below a rounding
boundary in both cases.

The [reference vectors](../../crates/numkit/tests/fixed_sinc.txt)
divide directed MPFR sine bounds by independent directed bounds for
π|x|. Denominator rounding depends on the sign of the numerator.

```sh
python3 -B tools/fixed_turns.py --sinc | diff - crates/numkit/tests/fixed_sinc.txt
cargo test --locked -p numkit --no-default-features --test fixed_turns
```
