# Compound growth at integer periods



With `apd`, [`Context::compound(x, n)`](../../crates/numkit/src/math/compound.rs)
rounds (1+x)^n and `Context::compound_m1(x, n)` rounds (1+x)^n − 1.
Use the latter for the growth per unit of initial principal. Both take
the original decimal rate per period and an `i32` period count. Neither
applies intermediate interest postings. The [loan example](../../crates/numkit/examples/loan.rs)
rounds each month's interest to cents, which can give a different total.

## Domain

Rates below −1, including negative infinity, signal `INVALID_OPERATION`.
A signaling NaN is quieted with the same flag. A zero count otherwise
gives one and a positive zero increment, including at −1 and quiet NaN.
For nonzero counts a quiet NaN propagates.

| Rate | Positive count | Negative count |
| --- | --- | --- |
| −1 | Positive zero, increment −1 | Both results are positive infinity with `DIVISION_BY_ZERO` |
| Either signed zero | One, increment keeps the zero sign | One, increment reverses the zero sign |
| Positive infinity | Both results are positive infinity | Positive zero, increment −1 |

## Exact calculation

For n = 1 round the sum or the rate directly. Otherwise let B = 1+x and
k = |n|. Compute V = B^k exactly when k times the larger of the
coefficient digit count and the absolute exponent of B is at most
max(100,000, 4p) at precision p. This also bounds alignment with one, up to
a carry digit. Longer powers use the bounds below, which cost less. An
exact context always computes V.

For n > 0 round V or V−1. For n < 0 divide 1 or the exact difference
1−V by V in the caller's context. No rounded reciprocal is subtracted
from one. An exact context rejects nonterminating quotients with
`INVALID_OPERATION` and signals `INSUFFICIENT_STORAGE` if the allocator
refuses the space for V.

## Tiny rates

If the exact power is too long, set y = nx. For
n outside {0,1} and 0 < |y| ≤ 1/16, Taylor's theorem gives

```text
(1+x)^n = 1 + y + R,    0 < R < 2 y².
```

The second derivative is n(n−1)(1+t)^(n−2) between 0 and x.
Its first factor is positive and at most 2n². The remaining factor
is at most (1−|x|)^(−|n|−2), since 1+|x| ≤ 1/(1−|x|).
Bernoulli's inequality bounds this by 1/(1−3|y|), below two.

Write |y| = M × U with U a power of ten, padding the coefficient to
at least p+2 digits at precision p. Let w be its resulting width.
When the adjusted exponent of y is below −w−2, R/U < 2|y|M < 1.
The increment magnitude then has integer part M for positive y or
M−1 for negative y in grid units, with a positive fractional tail.
Passing those digits and a sticky bit to the context decides even
ties and subnormals. The factor itself is strictly on the indicated
side of one, well inside half the smaller neighboring gap.

## Outward powers

For remaining inputs, enclose 1+x by rounding down and up. Negative
counts take reciprocals with endpoints reversed. Exponentiation by
squaring is monotone for these nonnegative bounds. Round each lower
product down and each upper product up. Internal exponent limits
are twice the global decimal limits. This leaves room for a final
subtraction or reciprocal near an exponent boundary.

Apply the final operation, including any subtraction, to both bounds
in copies of the destination context with fresh flags. Equal bounds
give the exact power. Otherwise require agreement in representation
and flags including inexactness. Also require that the rounded result
is outside the answer interval. For an increment, add one back using
outward rounding to establish that exclusion. This prevents an exact
answer from silently receiving inexact flags. Monotonicity and matching
conditions then decide the result, including pre-rounding tininess.
Bounds that already prove overflow, a value below a tenth of the least
subnormal, or an increment immediately above −1 use the corresponding
context rounding rules directly.

Start at p+16 digits, adding room for cancellation when |nx| < 1
and the increment is requested. Double the width and retry from the
original rate until the decision holds. Products, carries and scratch
space need additional storage. At most 32 binary exponent steps are needed
per endpoint and width. If the allocator refuses the space, the result is a
quiet NaN with `INSUFFICIENT_STORAGE`.

## Termination

Call a decimal of at most p+1 digits a boundary. These include every
representable value, midpoint and range threshold. A result that is no
boundary lies at a positive distance from all of them, and narrower bounds
eventually decide it. For a boundary the bounds have to meet instead. That
happens once the working precision holds V and every smaller power of B
exactly. Let m be the coefficient of B without trailing zeros.

- **Power, n > 0.** V has the digits of m^k. If V is a boundary these are at
  most p+1, and the first width already holds them.
- **Power, n < 0.** 1/V terminates only if m is a power of 2 or a power of
  5. The reciprocal is then the power k of the terminating decimal 1/B,
  and the previous case applies to it.
- **Increment, n ≥ 2, B not an integer.** Let s be the number of fractional
  digits of B. V and V−1 have exactly ks of them and end in a nonzero
  digit. Since |V−1| ≥ |x| ≥ 10^−s, a boundary has
  (k−1)s ≤ p. So ks ≤ 2p and V has at most 3p+2 digits.
- **Increment, n ≥ 2, B an integer.** The number of zeros at the end of
  B^k−1 is at most its valuation at 5. By the lifting-the-exponent lemma
  the valuation is that of B−1, of B+1 for even k, or of B²+1 for k
  divisible by four, plus that of k. It is therefore at most
  log₅(2k) + (k/2) log₅ B. A boundary has at most p+1 digits before those
  zeros, so with k < 2^31 we get k log₁₀ B < 3.6p + 55 digits.
- **Increment, n < 0.** Again 1/B must terminate and the last two cases
  bound the digits of its power k. V has at most log₂ 5 times as many
  because one of the two coefficients is a power of 2 and the other the
  same power of 5.

In every case V has at most 10p + 200 digits.

## Interchange words

`x.compound_round(n, mode)` rounds (1+x)^n once on all ten BID and DPD
words and returns `Status`, without an allocator. `DecimalInterchange`
has it for generic code and `InterchangeContext` has `compound`. The
domain, exponents of exact results and conditions are those above, for
every `i32` count.

A finite result is correctly rounded in every mode. An error interval
that leaves the rounding open gives quiet NaN with
`INSUFFICIENT_STORAGE`. The
[kernel](../../crates/numkit/src/interchange/transcendental/compound.rs)
takes the first case that applies. Let k = |n| and p be the precision.

1. If k|x| < 10^−(p+1), the Taylor bound above puts the result beside one
   by less than 2k|x|, below half the smaller spacing.
2. Otherwise x is at least 10^−82 and, below 10^281, B = 1+x is formed
   exactly in at most 282 digits. If B fits 154 digits, use the
   [exact powers](../power.md#exact-powers-and-midpoints) of up to 153
   digits, with a sticky remainder for a reciprocal. This covers every
   representable result and every midpoint.
3. Above 10^90 the result can lie next to a short x^n. If x^n is
   exact, the relative difference is below 2k/x. When that is less than
   one unit of its coefficient, padded to p+3 digits, the sign of n
   selects the side.
4. Enclose exp(±k|ln B|) with the [two workspaces](../power.md#bounds-for-the-two-working-precisions)
   of the power function, at y = n. At 10^281 or above, ln x replaces
   ln B. The error is below 10^−280, less than 2^30 units of the second
   workspace. The allowance of 2^41 times the next power of ten above k
   leaves room for it.

The [word vectors](../../crates/numkit/tests/word_functions.txt) use
libmpdec for rational results and `mpfr_compound_si` at 2048 bits
otherwise. They include midpoints, the neighbors of their inverse images,
rates on both sides of every threshold and the ends of the count range.
[Another guide](stable-logs.md#interchange-words) has the commands.

### Increments on BID and DPD words

Use `x.compound_m1_round(n, mode)` to round the increment once and
receive its status. The nearest-even form is `x.compound_m1(n)`.
`DecimalInterchange` exposes the rounded operation for generic callers
and `InterchangeContext::compound_m1` records the flags. For one period
a nonzero rate retains its own exponent. Otherwise the preferred
exponent is n times the smaller of zero and the input exponent for
positive counts, and zero for negative counts.

The [increment kernel](../../crates/numkit/src/interchange/transcendental/increment.rs)
uses the tiny-rate Taylor bound above, including the strictly positive
remainder when nx is negative. If B = 1+x is exactly a power of ten,
multiply its exponent by n and subtract one with a sticky tail across
large gaps. This preserves the side of a rounding boundary even for
an exponent far outside the destination range.

For other rates, take k = |n| and process its binary digits from the
leading one. For the current prefix j, enclose both P = B^j and the
positive geometric sum S = 1 + B + … + B^(j−1). Doubling the prefix
maps (P,S) to (P²,S(P+1)). If the next bit is one, follow that step
by (P,S) → (PB,SB+1). Start with (B,1). At the end,

```text
(1+x)^n − 1 =  xS     for n > 0,
(1+x)^n − 1 = −xS/P   for n < 0.
```

For a negative count use the opposite endpoint of P in each division.
All endpoints have 150 significant digits and separate signed 64-bit
exponents. Products and scaled dividends are below 10^300 and fit in
1,024 bits. At most 31 doubling steps per endpoint cover every `i32`
count including its minimum. Even the largest possible decimal exponent
times 2^31 is below 4 × 10^15.

Coincident bounds give the exact value. Otherwise the bounds are strict.
Every operation on positive magnitudes is strictly monotone in each
relevant input, so once an outward cut loses a nonzero tail both bounds
stay strict in subsequent operations that use that quantity. For a
negative increment the magnitude is strictly below one. Round just
inside the bounds and accept only matching representations and
conditions with a common floor. The common floor excludes any exact
word in the open interval. Unresolved rounding returns quiet NaN with
`INSUFFICIENT_STORAGE`.

[Tests](../../crates/numkit/tests/word_increment.rs) include exact
reciprocal periods, tiny signed results, overflow, traps and growth
factors equal to a power of ten. Regenerate the [exact and directed
MPFR vectors](../../tools/word_increment.py) on GNU/Linux with MPFR 4.2.

```sh
python3 -B tools/word_increment.py | diff - crates/numkit/tests/word_increment.txt
cargo test --locked -p numkit --no-default-features --test word_increment
```

## Independent checks

[Tests](../../crates/numkit/tests/compound.rs) use exact rational powers
and [directed MPFR vectors](../../crates/numkit/tests/compound.txt)
for all ten modes. [The generator](../../tools/decimal_compound.py)
uses MPFR 4.2 at 2048 bits, reverses input rounding for negative n and
rounds the subtraction and decimal conversion outward. Both end values
must agree under libmpdec on the result and flags. A six-period loan
increment lands on an exact midpoint and is checked separately by
exact decimal arithmetic.

```sh
python3 -B tools/decimal_compound.py > crates/numkit/tests/compound.txt
cargo test --locked --features apd,apr --test compound
```
