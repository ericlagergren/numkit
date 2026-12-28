# Shifted logarithms, exponentials and log-sum-exp

The 100,000-place work budget below is the default. Use
`Context::with_work_limit` to set a different budget.

The [allocation-backed Context methods](../../crates/numkit/src/math/extended/stable.rs)
accept decimal operands and return a `Decimal` using the caller's rounding
mode and exponent bounds.
See [checked shifted logarithms](fixed-logs.md) for signed fixed and runtime scales.

| Method | Real value | Exact and exceptional cases |
| --- | --- | --- |
| `log2p1(x)` | log₂(1 + x) | Integer logarithms of powers of two |
| `log10p1(x)` | log₁₀(1 + x) | Integer logarithms of powers of ten |
| `exp2m1(x)` | 2^x − 1 | Exact coefficients for small integer exponents |
| `exp10(x)` | 10^x | Integer exponents shift the decimal point |
| `exp10m1(x)` | 10^x − 1 | Integer exponents use a decimal shift followed by subtraction |
| `logaddexp(x, y)` | ln(exp(x) + exp(y)) | Negative infinity is an identity, positive infinity dominates |

NaNs propagate first, with signaling NaNs quieted and `INVALID_OPERATION`
raised. The shifted logarithms give negative infinity and
`DIVISION_BY_ZERO` at −1 and signal `INVALID_OPERATION` below −1.
All unary methods map positive infinity to positive infinity. At negative
infinity `exp10` gives positive zero and the shifted exponentials give −1.
The four shifted functions preserve both signs of zero.

The [real polylogarithms](polylog.md) include Li₁(x) = −ln(1−x)
for x < 1, with their own series and work limits.

For directed checks on both the representation and the flags, see
[certified shifted logarithms](certified-shifted-logs.md).

## Accuracy and resource limits

Exact cases round in the destination context, including its exponent
clamp. Other finite results use guarded approximations with `INEXACT`
and `ROUNDED`. Range flags follow the final result. Internal contexts
keep speculative conditions local. The guarded methods have no universal
correct-rounding guarantee. Inputs very close to a rounding boundary may
still select the adjacent value. The [certified exponential](certified-exp.md)
covers one step of log-sum-exp, with subsequent steps subject to the
guarded contract.

A workspace has at most 100,000 fractional decimal places, including
guard digits. Large input coefficients and exact arithmetic can use
additional storage. Unsupported exact-context computations and exhausted
workspaces signal `INSUFFICIENT_STORAGE` and return a quiet NaN.

## Certified shifted powers

[`exp2m1_certified` and `exp10m1_certified`](../../crates/numkit/src/math/certified_exp/powers/minus_one.rs)
round the entire shifted expression once. Their `_with_limit` forms cap
working places at the smaller of the requested limit and 100,000. Except
for NaNs, infinities and signed zeros, finite-precision contexts require
at least the destination precision p. Exact contexts support integers of
absolute value up to the cap. An unresolved decision raises only
`INSUFFICIENT_STORAGE` and returns a quiet NaN.

For a nonzero integer n of magnitude k, the coefficient of 10^n − 1
has k nines and exponent min(n, 0). Keep at most p+1 nines and adjust
the exponent for the removed suffix. A discarded nine proves a nonzero
tail beyond half. This includes n = Emax + 1, where the exact shifted
answer can still fit. The binary coefficients are 2^k − 1 for positive
n and 10^k − 5^k for negative n. Compute them through k = 4(p+1) and
k = p+1 respectively. Beyond those cutoffs at least two digits are
discarded including a nonzero last digit, excluding exact answers and
ties. Very negative inputs with b^x below 10^(−p−2) can use a smaller
positive perturbation of −1.

For other inputs use the [power bounds](certified-exp.md), subtracting
one outwards **before** destination rounding. A nonintegral decimal
power of either base is irrational since 2 divides each base exactly
once. Commit only if both resulting endpoints round inexactly to the
same signed representation with matching conditions. Double the working
places w on ambiguity, up to the cap. Alignment for subtraction stops at
4w+32 places. A long input can still require scanning its full coefficient.

For a tiny input with adjusted exponent a ≤ −w−3, enclose t = x ln(b)
directly. Convexity and the absolute Taylor tail give
0 < exp(t)−1−t < t² < 10^(2a+3) ≤ 10^(a−w). Add the last bound to the
upper endpoint only. This keeps the quadratic correction enclosed even
when the leading term lies extremely close to a rounding boundary.

The [directed MPFR generator](../../tools/certified_shifted_powers.py)
covers near-ties, narrow exponent limits and tiny inputs. The
[regression tests](../../crates/numkit/tests/certified_shifted_powers.rs)
also compare integer cases with exact coefficients and exercise budget
failures and sticky flags.

## Guarded functions

### One-argument functions

The ordinary evaluation has 32 extra places plus an allowance for
cancellation or multiplication by a large exponent. The shared
[working kernels](../../crates/numkit/src/math/work.rs) evaluate the
logarithm as a mantissa contribution plus a multiple of ln(10), and the
exponential with its decimal exponent kept separate. A guard-digit test
can request a second evaluation with more places.

- Near −1, form 1 + x in an exact context before taking a logarithm.
  If the stored exponent exceeds 100,000, omitting the one changes
  ln(x) by less than 1/x. Handle a large exact power of ten separately
  so that `log10p1` approaches its integer answer from above.
- For |x| below 10^(−p−32), where p is the target precision, scale
  the mantissa by 1/ln(b) or ln(b) and restore the original exponent.
  The relative corrections in ln(1+x)/x and (exp(t)−1)/t, t = x ln(b),
  are O(|x|). This retains significant digits even when the input
  exponent is far outside the workspace. The irrational factor can
  leave the linear term closer to a rounding boundary than one input
  quantum. Unless the quadratic term lies at least 32 places below that
  quantum, evaluate the full shifted function when cancellation fits
  the workspace, so a retry retains the term. For `exp10` keep the side
  of one indicated by the sign of x.
- For a large negative exponent the shifted exponential approaches −1
  from above. When this gap is below the guard digits a positive tail
  keeps the correct side for directed rounding. At magnitude 10¹⁹ or
  above, 2^|x| and 10^|x| exceed every supported destination range.
- For binary integer exponents up to 4(p+8) in magnitude, use 2^n or
  5^n × 10^(−n) before subtraction. The coefficient construction is
  limited to n ≤ 100,000. Larger positive powers beyond 4(p+8) have
  more digits than the requested precision. In exact contexts the
  base-ten subtraction also has a 100,000-place limit.

### Two-argument function

Let a be the larger operand and b the smaller. Adding the positive
correction ln(1 + exp(b−a)) to a avoids forming either large exponential.
If the gap has magnitude at least 10¹⁹, the correction lies below every
input and output quantum. Keep its positive sign, including when a is
zero and the result underflows.

Otherwise start at p + 48 working digits. Compute exp(b−a) with
`exp_certified` in a private context. For a subnormal intermediate,
recompute with the decimal exponent stored separately. When the
exponential is below the working places, use it as the leading term of
the correction. Else increase the logarithm's working precision by the
number of places lost when adding one.

Apply a relative guard margin of roughly 10^(24−w) at working precision
w. This reserves room for up to 19 integer digits in the gap and for
evaluation error. Round the sums with the smaller and larger correction
independently in copies of the destination context. Require agreement on
representation and flags, including inexactness. On disagreement, double
the working precision and recompute from the original operands. This
retry matters when a is negative and almost cancels the correction.

## Certified log-sum-exp

[`Context::logaddexp_certified`](../../crates/numkit/src/math/certified_exp/logaddexp.rs)
encloses both the gap and the correction. It uses the same NaN and
infinity rules as `logaddexp`. Every finite result must have an inexact
projection. If x, y and the exact answer were rational with a common
denominator D, the equality of exponentials would give a nonzero
polynomial over the integers vanishing at exp(1/D), after clearing
negative powers. This contradicts the transcendence of e.

1. Round b−a toward both infinities in private contexts with w digits
   and the full exponent range. Pass these endpoints through the
   [directed exponential](certified-exp.md) without narrowing them
   to the destination.
2. Let t be an endpoint for exp(b−a). For t ≥ 10^−w, form 1+t exactly
   and use the [directed logarithm](certified-log.md). For a smaller
   nonnegative t, integrating 1/(1+s) from zero to t gives
   t(1−10^−w) ≤ ln(1+t) ≤ t. The separate exponent keeps the correction
   even when it lies below the smallest representable positive number.
3. Add both bounds to a with the destination settings. Commit only
   agreeing inexact representations and conditions, otherwise double w
   up to the limit. If the upper gap is at most −10¹⁹, the correction
   lies strictly between zero and 10^(−4·10¹⁸), since e⁵ > 100. Every
   possible input quantum and every destination rounding boundary is on
   a grid coarser than 10^(−2·10¹⁸). A positive perturbation below the
   input quantum and the adjacent rounding boundaries therefore suffices.
   For a = 0 round a positive value below half the least subnormal.

For finite operands, `logaddexp_certified_with_limit` needs a finite
destination precision p and a budget at least p. Start at p+24 places
or the limit if smaller. Both methods cap w at 100,000. Exact products
may use 2w digits plus carry space. The initial subtraction and final
addition can also operate on full input coefficients. Failure to decide
returns a quiet NaN and raises only `INSUFFICIENT_STORAGE`.

The [MPFR generator](../../tools/certified_logaddexp.py) uses the direct
expression, with MPFR `log1p` for extreme tails when one argument is zero.
The [tests](../../crates/numkit/tests/certified_logaddexp.rs) exercise
both argument orders, cancellation, signed zeros, the smallest stored
exponent and exhaustion.

## Interchange words

`exp10_round`, `exp2m1_round`, `exp10m1_round`, `log2p1_round` and
`log10p1_round` give the same functions on all ten BID and DPD words
without an allocator. Each takes a `Rounding` and returns the word with
its `Status`. `DecimalExpRound` has them for generic code. The short
forms, such as `x.log10p1()`, round to nearest even and drop the flags.
Domain, special values and conditions follow the table above.

```rust
use numkit::{Bid64, Rounding, Status};

let x = "99".parse::<Bid64>()?;
assert_eq!(x.log10p1_round(Rounding::Up), ("2".parse()?, Status::EMPTY));
let rate = "1e-20".parse::<Bid64>()?;
let (z, flags) = rate.exp10m1_round(Rounding::Floor);
assert_eq!(z.to_string(), "2.302585092994045E-20");
assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
# Ok::<(), numkit::ParseError>(())
```

A finite result is correctly rounded in every mode. If the error
interval leaves the rounding open, the call returns quiet NaN with
`INSUFFICIENT_STORAGE`. The [binary kernels](../../crates/numkit/src/elementary/approx.rs)
run first and reject any interval near a boundary. The
[decimal intervals](../../crates/numkit/src/interchange/transcendental.rs)
then decide what is left, with these rules and bounds.

- A power of two or ten with a nonintegral decimal exponent is
  irrational. So is a logarithm to either base unless 1 + x is an
  integral power of the base. All exact results and midpoints therefore
  come from integers. 2^n − 1 is formed exactly for −103 ≤ n ≤ 236 and
  has too many digits for a midpoint elsewhere. 10^n − 1 is formed for
  |n| ≤ p + 4 at precision p. Beyond that it lies next to 10^n or −1 by
  less than half the smaller spacing.
- 1 + x is formed exactly before comparing it with a power. For
  x = 10^n with n > p + 2 the result of `log10p1` lies above n by less
  than 10^−n, which decides every mode without aligning the exponents.
- For |x| < 10^−16 put t = x ln b. The series for (exp(t) − 1)/t and
  ln(1 + x)/x have an error below 64 × 10^−150 and the constants are
  truncated at 150 places. Multiplication by the exact significand of x
  keeps the relative error below 10^−146 at any exponent. The
  series retains the quadratic term.
- Otherwise the interval has an absolute error below 10^−116 relative
  to the leading digit of the power, or 10^−121 for a logarithm. The
  argument exceeds 10^−17, so subtracting one leaves 99 significant
  digits. `exp10` splits off the integer part of x first.
- For x < −(p + 4), or four times that in base two, the shifted
  exponential lies above −1 by less than half a spacing. Magnitudes
  above 6,000,000 are beyond both exponent limits of every word.

The [generator](../../tools/word_functions.py) evaluates the MPFR
function at both ends of a 2048-bit enclosure of the input and requires
equal libmpdec results and conditions in all ten modes. Besides ordinary
values it takes the neighbors of inverse images of midpoints, the ends
of the exponent range and, for tiny inputs, the denominators of the
continued fractions of ln b and 1/ln b. These are the coefficients whose
linear term lies closest to a boundary, to about 10^−140 at 70 digits.
The [tests](../../crates/numkit/tests/word_functions.rs) also round exact
powers as digit strings and compare with `Context`. A
[unit test](../../crates/numkit/src/interchange/transcendental/tests.rs)
compares both evaluation paths.

```sh
python3 -B tools/word_functions.py | diff - crates/numkit/tests/word_functions.txt
cargo test --locked --features alloc --test word_functions
python3 -B tools/word_functions.py --full > /tmp/words.txt
WORD_VECTORS=/tmp/words.txt cargo test --locked --test word_functions -- --ignored
```

### Two-argument logarithm on BID and DPD words

All ten word types also have same-format `const` methods `logaddexp`
and `logaddexp_round`. The first uses nearest rounding with ties to even.
The second accepts a rounding mode and returns both the value and
status. The [word implementation](../../crates/numkit/src/interchange/transcendental/logaddexp.rs)
propagates NaNs first. Positive infinity dominates. Negative infinity
returns the other operand with its quantum and any subnormal flag.

For finite inputs let a ≥ b, D = a − b and t = exp(−D). The result
a + ln(1+t) exceeds a by at most ln 2. At precision p, if a is nonzero
and its adjusted exponent e exceeds p, even the spacing toward +∞
at a negative power of ten is at least 10^(e−p) ≥ 10. Round the result
from just above a. If D ≥ 4,000,000, the correction lies strictly
between zero and 10^−1,700,000, below half the least subnormal in
every word format. This includes a positive result for either sign
of zero and a negative result for a negative least subnormal.

Otherwise enclose the gap with 150 fractional places. Each scaled
operand has magnitude below 10^222. Divide the lower gap by an upper
bound on ln 10, taking the integer quotient k. This gives
D = k ln 10 + r with 0 ≤ r < 2.31. Enclose exp(r/256) using a positive
Taylor series, square eight times and take the reciprocal to get
t = m × 10^−k. Keep k separate. With z = t/(2+t),

```text
ln(1+t) = m × 10^−k × 2/(2+t) × Σ z^(2j)/(2j+1),  j ≥ 0.
```

The exponential and logarithm series have successive ratios below
1/100 and at most 1/9 respectively. A last included term bounds the
remaining positive tail. Stop when this term fits one grid unit or
after 64 and 160 updates respectively. All products fit in 1,024 bits.

Add both correction bounds to a with the [fused sum](../../crates/numkit/src/fixed/scaled256.rs).
Require equal signs, rounded representations and conditions. Two
inexact endpoints with a common floor also exclude an exact destination
value inside the enclosure. Independently, the Lindemann–Weierstrass
theorem implies that a finite answer c is transcendental. Otherwise
exp(a) + exp(b) − exp(c) = 0 would give a nontrivial algebraic relation
linear in exponentials of distinct algebraic numbers, after collecting
equal terms. Even so, severe cancellation may prevent a rounding decision.
In that case the call returns a quiet NaN with `INSUFFICIENT_STORAGE`.

[Tests](../../crates/numkit/tests/word_logaddexp.rs) use [directed MPFR
and libmpdec](../../tools/word_logaddexp.py) for all ten modes, including
the subnormal range and near cancellation around −ln 2.

```sh
python3 -B tools/word_logaddexp.py | diff - crates/numkit/tests/word_logaddexp.txt
cargo test --locked -p numkit --no-default-features --test word_logaddexp
```

## Independent checks

[The generator](../../tools/stable_logs.py) uses the five dedicated
MPFR 4.2 unary operations. For log-sum-exp it evaluates the direct
expression with 2,048-bit intermediate exponentials and a directed
logarithm. Both bounds must agree after libmpdec rounding, including
status. [The tests](../../crates/numkit/tests/stable_logs.rs) cover all
ten modes, near cancellation, extreme exponents, domain errors, traps,
exact powers, exhaustion and directed tails.

Regenerate on GNU/Linux with `libmpfr.so.6` installed.

```sh
python3 -B tools/stable_logs.py > crates/numkit/tests/stable_logs.txt
cargo test --locked --features alloc --test stable_logs
```

## Checked exponentials at fixed and runtime scales

The five signed `Fixed*` widths, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal` support const
`checked_exp(mode)`, `checked_exp2(mode)` and `checked_exp10(mode)`
without allocation. All three
[checked operations](../../crates/numkit/src/fixed/exponentials.rs)
round once at the fixed scale or the finest fitting runtime scale for
an inexact answer. An exact decimal power prefers coefficient one.
An exact binary power prefers its terminating coefficient. For example,
`Scaled128::new(30, 1).checked_exp10(Rounding::HalfEven)` gives
coefficient 1 and scale −3. Both zero signs give positive one rounded
to the destination.

Overflow gives `ConversionError::Range`. If the bounded workspace
cannot resolve rounding, the method returns `ConversionError::Inexact`.
The existing guarded `try_exp2_round` approximation keeps its contract.

### Exact cases and extreme arguments

The natural exponential is transcendental at every nonzero rational
input by the Hermite–Lindemann theorem. This excludes exact results
and midpoint ties for both exp(x) and exp(x) − 1 at such inputs.

For an integer exponent n, represent 10^n by shifting the exponent
and evaluate 2^n as an integer coefficient or a power of five with
an exponent shift. At most 78 significant digits are needed to detect
any representable result or midpoint. The
[integer kernel](../../crates/numkit/src/elementary.rs) retains powers
through 153 digits. A noninteger decimal exponent gives an irrational
result for bases two and ten because their prime factor 2 has
multiplicity one.

For |x| ≥ 10^11 even the smallest base gives a result beyond every
scale in the growth or decay direction. A substitute with exponent
±2^40 preserves overflow or the directed rounding below half the
smallest quantum. For 0 < |x| < 10^−90 the mean value theorem gives
0 < |b^x−1| < 3 × 10^−90. Use 1 ± 10^−80 on the same side of one.
The distance stays below half a 10^−77 quantum, and a finer fixed
scale cannot fit a value that close to one. This preserves directed
rounding and the behavior of `ZeroFiveUp`.

### Bounds and checks

For the other inputs, evaluate exp(x ln b) with the
[power workspace](../power.md#bounds-for-the-two-working-precisions).
In units of 2^−960 the errors of ln 2 and ln 10 are below 8,192.
For the natural exponential the factor ln e is exactly 2^960 units.
Multiply by the exact coefficient in double width. If the input
exponent is negative, divide by its power of ten, at most 10^166.
The scaled product after division fits in 999 bits and has error below
2^50 units. Reduction by at most 10^11 + 1 decades costs less than
another 2^50. With the reduced exponential derivative below 11 and
series and squaring errors below 2^41, an allowance of 2^57 units
encloses the reduced mantissa.

Keep 100 fractional mantissa digits and a sticky bit per endpoint.
Require equal coefficients and scales, or overflow at both ends. At
each fixed candidate scale rounding is monotone. When both endpoints
select the same scale, finer scales already overflowed at the lower
endpoint and this scale fits even at the upper endpoint.

The [generator](../../tools/fixed_exps.py) uses exact powers and
directed 2048-bit MPFR evaluations. Both endpoints must round alike
under libmpdec at the destination scale. [Additional tests](../../crates/numkit/tests/fixed_exps.rs)
exercise signed zeros, const ties, extreme scales and all ten modes.

```sh
python3 -B tools/fixed_exps.py | diff - crates/numkit/tests/fixed_exps.txt
cargo test --locked -p numkit --no-default-features --test fixed_exps
```

### Checked powers minus one

Use `checked_exp_m1(mode)`, `checked_exp2m1(mode)` and
`checked_exp10m1(mode)` on the same eleven formats. All three preserve
the sign and scale of zero. They report `Range` on overflow and
`Inexact` on unresolved rounding. Subtracting one before the only
destination rounding lets `Numeric<4, 0>` represent 10^4 − 1 exactly
even though 10^4 would overflow.

**Integer exponents in bases two and ten.** Subtract one from the
exact coefficient and exponent pair using the
[guarded sum](../../crates/numkit/src/fixed/scaled256.rs).
For 10^n − 1 this retains the required nines and the positive tail
of any nonempty omitted suffix. For a negative n the magnitude is
1 − 10^n. The binary coefficient path also resolves every possible
exact result and tie. For positive n beyond the exact power kernel,
2^n − 1 has more than 78 digits and ends in an odd digit. For negative
n with k = −n, the magnitude coefficient 10^k − 5^k ends in 5 and has
k digits, again more than 78 in every remaining case.

**Outside the cancellation region.** When |x| ≥ 0.01 the magnitude of
b^x − 1 exceeds 0.006 for all three bases. Expand each truncated power
endpoint outwards before subtracting one. The 100 retained fractional
mantissa digits more than cover the loss near one. Limit remote
exponents to ±3 × 10^9 for subtraction. This stays within the
[alignment bounds](../../proofs/terms.rs). Even a 154-digit coefficient
at the negative limit leaves −1 plus a strictly positive displacement
below every rounding threshold from −1. At the positive limit the
result still overflows every format.

**Small arguments.** For 0 < |x| < 0.01 let a be the adjusted exponent
of x. Set p = |x| ln b × 10^−a and t = p × 10^a, so p < 24 and
t < 0.024. Compute the magnitude divided by 10^a with the
[normalized series](../../crates/numkit/src/interchange/transcendental/power.rs)

```text
p (1 + s t / 2! + t² / 3! + s t³ / 4! + …),    s = sign(x).
```

In units of 2^−960 the normalized argument p has error below 2^17
from the logarithm error times at most ten and one division. Since
a ≤ −3 the error of t is below 256 units. For a ≤ −291 its integer
approximation is zero since 24 × 2^960 < 10^291. This avoids allocating
or computing a power proportional to an extreme scale. The series'
partial derivatives in p and t have magnitudes below 2 and 48 on this
box, by comparison with exp(t) and p exp(t).

Each term after the first contracts by a factor below 1/64. Rounding
the product and dividing by the next integer amounts to one downward
rounding, giving term error below two units. At most 163 terms suffice
for the computed term to vanish, since the first is below 2^965 units.
At that point fewer than three units remain in the exact tail at the
computed arguments. The argument errors, term errors and tail fit
within 2^20 units. Transfer both mantissas with the original sign and
the separate exponent a, including tiny negative results that round
to negative zero on `DotNetDecimal`.

**Tiny natural increments.** If a ≤ −84, Taylor's theorem gives
0 < exp(x) − 1 − x < x² < 10^(2a+2). Use x + 10^(a−81) to keep
that strict direction even when the small quadratic term would fall
below the workspace resolution. Every usable quantum near x has
spacing at least 10^(a−77), including when moving toward zero from
a negative power of ten. The grid points and halfway points on every
such scale are multiples of 10^(a−78), as is x. Thus no other grid
point or halfway point lies between x and the witness. Its coefficient
needs at most 83 digits. The correction can force a coarser runtime
scale or fixed-scale overflow at the maximum coefficient.

[The additional vectors](../../crates/numkit/tests/fixed_shift.txt)
use the dedicated MPFR 4.2 functions, exact powers and one-sided
bounds at very negative integers. Both directions must agree in all
ten modes. The [natural exponentials](../../crates/numkit/tests/fixed_natural_exps.txt)
also sample both sides of ln 2, ln(3/2), the correction threshold
and the extreme runtime scales.

```sh
python3 -B tools/fixed_exps.py --natural | diff - crates/numkit/tests/fixed_natural_exps.txt
python3 -B tools/fixed_exps.py --shifted | diff - crates/numkit/tests/fixed_shift.txt
cargo test --locked -p numkit --no-default-features --test fixed_exps
```

## Checked hyperbolic functions at fixed and runtime scales

The [same eleven formats](../../crates/numkit/src/fixed/exponentials.rs)
provide const `checked_sinh(mode)`, `checked_cosh(mode)` and
`checked_tanh(mode)`. The odd functions preserve the sign and scale of
zero. Both zero signs give one rounded to the destination for cosh.
The operations round once, using the finest fitting runtime scale for
inexact results. They return `Range` for overflow and `Inexact` if the
allocation-free workspace cannot decide rounding.

For a nonzero rational input none of the three results can be rational.
A rational result would give a polynomial equation of degree at most
two for exp(x), contradicting the Hermite–Lindemann theorem. This
excludes exact results and midpoint ties outside the zero cases.

### One exponential for both signs

Let t = |x|. For 10^−42 ≤ t < 10^11 use the
[reduced exponential](../../crates/numkit/src/interchange/transcendental/power.rs)
above. Write exp(t) = u × 10^n for the chosen integer n ≥ 0, and
v = 10^(−2n)/u. Thus exp(−t) = v × 10^n. Use

```text
sinh(t) = (u − v) × 10^n / 2
cosh(t) = (u + v) × 10^n / 2
tanh(t) = (u − v) / (u + v)
```

The computed center U is at least one by construction, and differs
from u by at most 2^57 units of 2^−960. In particular u > 1/2 even
if reduction moves across a decade boundary. Since uU > 1/2,
reciprocation amplifies the error by less than two. Divide by 10^(2n)
using integer truncation when n < 146. For n ≥ 146, substituting zero
for 10^(−2n)/U costs less than one unit. Thus the computed center V
differs from v by at most 2^58 + 2 units including both divisions.
The sum and difference errors are below 2^59 units.

The computed denominator U + V is at least one. The quotient error
before truncation is bounded by the sum of the numerator and
denominator errors divided by U + V because the true quotient has
magnitude below one. The allowance of 2^62 units covers this and the
final division, as well as either half-sum or half-difference.

Normalize the mantissa and its error together before transferring
decimal digits. At n = 0 use sinh(t) ≥ t, cosh(t) ≥ 1 and
tanh(t) ≥ t/(1+t), the last by exp(2t) ≥ 1+2t. At n ≥ 1,
u > 1/2 and v < 0.02. At most 43 decimal shifts suffice. The
scaled error remains below 2^205 units, and the mantissa stays
below 11. Project both endpoints with the sign of x for sinh and
tanh, and positive sign for cosh. Require matching representations
or overflow at both endpoints.

### Strict limiting cases

- For 0 < t < 10^−42 write a for the adjusted exponent of t.
  Taylor's theorem with cosh(t) < 2 gives
  0 < sinh(t) − t < t³ and 0 < cosh(t) − 1 < t².
  Integrating tanh²(s) from 0 to t gives 0 < t − tanh(t) < t³,
  since 0 < tanh(s) < s for s > 0. Here t³ < 10^(a−81).
  Use the same one-sided correction as for exp(x) − 1, increasing
  the magnitude for sinh and decreasing it for tanh. For cosh use
  1 + 10^−80.
- For t ≥ 100, 0 < 1 − tanh(t) < 2 exp(−200) < 10^−86.
  Use magnitude 1 − 10^−80, preserving the side when rounding
  toward zero or by `ZeroFiveUp`. The smallest fitting quantum
  near one is at least 10^−77 on either side.
- For t ≥ 10^11 both sinh(t) and cosh(t) exceed exp(t)/4,
  beyond the largest scale and coefficient even at i32::MIN scale.

The [vectors](../../crates/numkit/tests/fixed_hyperbolics.txt) use
directed MPFR evaluations and the strict saturation bound for tanh
at t ≥ 512. Cases include both sides of the correction thresholds,
a change of decade and exponent limits at full coefficient width.

```sh
python3 -B tools/fixed_exps.py --hyperbolic | diff - crates/numkit/tests/fixed_hyperbolics.txt
cargo test --locked -p numkit --no-default-features --test fixed_exps
```
