# Checked logarithms at fixed and runtime scales

The five signed `Fixed*` widths, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal` provide [the following const
methods](../../crates/numkit/src/fixed/shifted_logs.rs). Each rounds
once at the destination, without allocation.

| Base | Logarithm of x | Logarithm of 1+x |
| --- | --- | --- |
| e | `checked_ln(mode)` | `checked_ln_1p(mode)` |
| 2 | `checked_log2(mode)` | `checked_log2p1(mode)` |
| 10 | `checked_log10(mode)` | `checked_log10p1(mode)` |

A zero argument to the logarithm gives `ConversionError::DivisionByZero`.
A negative argument gives `NonFinite`. For shifted methods these tests
apply to 1+x. Overflow gives `Range`. A rounding decision that the fixed
workspace cannot resolve gives `Inexact`.

The shifted methods preserve the sign and scale of zero. Other exact
results prefer scale zero on runtime formats, including positive zero
at x = 1 for the ordinary logarithms. Inexact answers use the finest
scale whose rounded coefficient fits.

## Log-sum-exp

For two operands of the same type, `x.checked_logaddexp(y, mode)`
rounds ln(exp(x) + exp(y)) once. Write a = max(x,y), b = min(x,y)
and D = a − b. The answer is a + ln(1 + exp(−D)), strictly above a
by at most ln 2. The [bounded difference](../../crates/numkit/src/bounded/terms.rs)
uses 81 leading positions for two inputs of at most 77 digits each.
If a smaller operand loses any digits, its leading digit is at least
five places below the larger one. The sticky bit and borrow preserve
the sign and leading position of the difference.

Two cases need only the direction of the correction.

* When the adjusted exponent of nonzero a is at least 78, even the
  spacing toward zero just below a power of ten is at least 10 for
  a 77-digit coefficient. Half that spacing exceeds ln 2.
* When D ≥ 10^10, the correction is less than exp(−D), hence less
  than 10^(−2147483649) because exp(3) > 10. This is below half of
  the finest quantum even at the maximum signed 32-bit scale.

In either case a is already representable. Add 10^(−2147483649)
using the same bounded sum to select the correct side of a. This
also handles a zero, the asymmetric coefficient limits and a carry
that requires a coarser runtime scale.

Otherwise |a| < 10^78 and |b| < 10^79. Enclose both magnitudes at
150 fractional places using at most 229 decimal digits. This gives
a gap interval of width at most two units. The
[shared word kernel](stable-logs.md#two-argument-logarithm-on-bid-and-dpd-words)
uses a larger gap limit here to cover the runtime scales. Dividing
the lower gap by an upper bound on ln 10 gives an integer k < 5 × 10^9.
The upper remainder stays below ln 10 + (k+3) × 10^−150 < 2.31.
The directed series bounds still apply and the signed 64-bit exponent
holds −k−150, including beyond the signed 32-bit scale range.

[Add both correction bounds](../../crates/numkit/src/interchange/transcendental/logaddexp.rs)
to a before choosing a scale. Require matching signs and matching
rounded coefficients and scales. Two overflowing endpoints give
`ConversionError::Range`. Other unresolved cases give
`ConversionError::Inexact`. For example two equal arguments close
to −ln 2 can cancel 76 digits, leaving enough information to round
to a fixed quantum but too little for a full `Scaled256` coefficient.

The [tests](../../crates/numkit/tests/fixed_logaddexp.rs) cover both
operand orders in all ten modes. The [generator](../../tools/fixed_logaddexp.py)
checks directed MPFR brackets with Arb before projecting each endpoint
with libmpdec. It uses MPFR 4.2 on LP64 and python-flint 0.9.0.

```sh
python3 -B tools/fixed_logaddexp.py | diff -u crates/numkit/tests/fixed_logaddexp.txt -
cargo test --locked -p numkit --no-default-features --test fixed_logaddexp --test word_logaddexp
```

## Ordinary arguments

Write x = M × 10^e with positive integer coefficient M. Check whether
M is a power of ten for `checked_log10`. For `checked_log2`, a positive
e introduces a factor of five. Otherwise M must be divisible by 5^(−e)
with power-of-two quotient. Since 5^111 exceeds every coefficient, test
only −110 ≤ e ≤ 0. The coefficient can have fewer digits than the
magnitude of e. For example 5^100 × 10^−100 is exactly 2^−100, although
the coefficient has only 70 decimal digits.

For the remaining inputs use the absolute logarithm bound below.
An input other than one differs from it by at least 10^−77. By
monotonicity and ln(1+t) ≥ t/(1+t) for positive t, all three log
magnitudes then exceed 10^−78. Before transferring decimal endpoints
multiply the center and error by ten together until the center reaches
one. This takes at most 78 shifts, keeps the shifted center below ten
and the shifted error below 2^313 units, and retains at least 100
significant digits near one. No shift is needed for magnitudes above one.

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

A rational logarithm of a rational in base two or ten must be integral.
Indeed, both bases have exactly one factor of two, so the reduced
logarithm's denominator must divide one. A nonzero rational natural
logarithm is impossible by the Hermite–Lindemann theorem. This resolves
all possible exact values and midpoint ties.

For `checked_ln_1p` at a ≤ −84, 0 < x − ln(1+x) < x² < 10^(2a+2)
by integrating t/(1+t) between zero and x. Use x − 10^(a−81) to
preserve this strict direction. Any fitting decimal grid between
these numbers has spacing at least 10^(a−77), including immediately
below a power of ten. The input itself lies on its original grid.
Even with directed or 05Up rounding, the true value and the witness
therefore round identically. The witness needs at most 83 coefficient
digits.

## Bounds

Use the [power workspace](../power.md#bounds-for-the-two-working-precisions)
with unit 2^−960. The logarithm argument's adjusted exponent has magnitude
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
values, neighbors of one, reciprocal powers of two, the widest coefficient and the
full signed scale range in all ten modes.

```sh
python3 -B tools/fixed_logs.py | diff - crates/numkit/tests/fixed_logs.txt
python3 -B tools/fixed_logs.py --standard | diff - crates/numkit/tests/fixed_standard_logs.txt
cargo test --locked -p numkit --no-default-features --test fixed_logs
```

## Inverse hyperbolic functions

All eleven [signed formats](../../crates/numkit/src/fixed/shifted_logs.rs)
support the following const methods without allocation. They round
once, using the finest fitting runtime scale for inexact results.
They return `Range` for overflow and `Inexact` if the fixed workspace
cannot establish the rounding decision.

| Operation | Domain | Exact results |
| --- | --- | --- |
| `checked_asinh(mode)` | All inputs | Preserve zero sign and scale |
| `checked_acosh(mode)` | x ≥ 1 | At one, positive zero with preferred scale zero |
| `checked_atanh(mode)` | −1 < x < 1 | Preserve zero sign and scale |

Inputs outside the domain give `NonFinite` except that both poles of
atanh give `DivisionByZero`. Check these conditions before forming
any approximate values. A nonzero rational result would make its
exponential algebraic, contrary to the Hermite–Lindemann theorem.
Indeed the defining formula for each hyperbolic function would give
a polynomial of degree at most two in that exponential. This excludes
all further exact results and midpoint ties.

### Exact squares and aligned sums

Let t = |x| and a be its adjusted exponent. Restore the sign for
asinh and atanh after evaluating at t. For t ≥ 10^−42 the
[integer kernel](../../crates/numkit/src/interchange/transcendental/power/shifted_log.rs)
uses

```text
asinh(t) = ln(t + sqrt(t² + 1))
acosh(t) = ln(t + sqrt(t² − 1))
atanh(t) = (ln(1+t) + |ln(1−t)|) / 2.
```

For the first two, set k = max(a, 0) and m = t × 10^(150−k).
This is an exact integer since the original exponent is at least
k−118, including the smallest inputs reaching the kernel. Also
10^108 ≤ m < 10^151. For k ≤ 150 take the integer square root q
of m² ± 10^(300−2k), with plus for asinh. Both the square and
the sum lie below 10^303 and fit in 1,024 bits. For k > 150 the
perturbation has magnitude strictly between zero and one. The floor
of the square root is then m for asinh and m−1 for acosh.

In either case n = m+q lies in [10^150, 10^152). For k > 0 or
t ≥ 1 the lower bound follows from m alone. Otherwise the plus
sign gives q ≥ 10^150. The true logarithm argument lies in
[n, n+1) × 10^(k−150), so using n introduces a logarithm error
less than 1/n ≤ 10^−150. An allowance of 2^464 units of 2^−960
covers this and the ordinary logarithm error.

For atanh, 10^−42 ≤ t < 1 implies −118 ≤ e ≤ −1.
Form 1±t at exponent e using at most 119 digits in 512 bits.
Both log arguments are strictly positive and no subtraction of
logarithms is needed after taking magnitudes. The allowance of
2^53 units covers both logarithm errors and truncation in halving.

Normalize the result and error together as for ordinary logarithms.
For 0 ≤ t ≤ 1, asinh(t) ≥ t/2, and for 0 ≤ t < 1, atanh(t) ≥ t.
For acosh, t > 1 implies t−1 ≥ 10^−77, and cosh(s)−1 ≤ s²
for 0 ≤ s ≤ 1. At most 43 decimal shifts suffice. Even the larger
error allowance then remains below 2^607 working units.

### Tiny arguments

For 0 < t < 10^−42, both t−asinh(t) and atanh(t)−t are positive
and below t³. Integrate the derivative differences from zero to t,
using 1−1/sqrt(1+s²) ≤ s² and s²/(1−s²) < 2s² for positive s in
this interval. Since t³ < 10^(a−81), the same strict displacement
used for ln(1+x) applies. Move the magnitude inward for asinh and
outward for atanh, preserving the direction at the finest runtime
scale and at a coefficient limit.

The [additional vectors](../../crates/numkit/tests/fixed_inverse_hyperbolics.txt)
cover both poles and their decimal neighbors, the transition at k = 150,
the widest aligned sums, exact zeros and all ten rounding modes.

```sh
python3 -B tools/fixed_logs.py --inverse | diff - crates/numkit/tests/fixed_inverse_hyperbolics.txt
cargo test --locked -p numkit --no-default-features --test fixed_logs
```
