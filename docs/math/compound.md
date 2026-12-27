# Compound growth at integer periods

With `alloc`, [`Context::compound(x, n)`](../../crates/numkit/src/math/compound.rs)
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

For n = 1 round the sum or the rate directly. Otherwise form the exact
base B = 1+x when alignment spans at most 100,000 decimal positions.
Let k = |n|. Compute V = B^k exactly when k times the larger of the
coefficient digit count and the absolute exponent of B fits 100,000.
This also bounds alignment with one, up to a carry digit.

For n > 0 round V or V−1. For n < 0 divide 1 or the exact difference
1−V by V in the caller's context. No rounded reciprocal is subtracted
from one. An exact context rejects nonterminating quotients with
`INVALID_OPERATION` and signals `INSUFFICIENT_STORAGE` outside the
exact work budget.

## Tiny rates

If the exact calculation would exceed its budget, set y = nx. For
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
original rate until the decision holds. The rate digit count, finite
context precision and working width are capped at 100,000 digits.
Products, carries and scratch space need additional storage. At most
32 binary exponent steps are needed per endpoint and width.
Unresolved results yield a quiet NaN with `INSUFFICIENT_STORAGE`.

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
cargo test --locked --features alloc --test compound
```
