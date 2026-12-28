# Pairwise decimal means

With `alloc`, [`Context::geometric_mean` and `Context::harmonic_mean`](../../crates/numkit/src/math/means.rs)
take two finite nonnegative operands. NaNs propagate first. Infinities
and negative nonzero operands give a quiet NaN and `INVALID_OPERATION`.
For valid pairs the result is positive zero if either operand is zero,
including two negative zeros. This extends both means continuously to
the boundary of the nonnegative quadrant.

Both operations round once in the caller's mode. An exact context rejects
an irrational geometric mean or a nonterminating harmonic mean with
`INVALID_OPERATION`. No product, sum or reciprocal is rounded in the
caller’s exponent range along the way.

## Geometric mean

For x = A × 10^a and y = B × 10^b, form the exact coefficient AB and
store a + b separately. Their sum fits a signed 64-bit exponent even
when it exceeds the decimal context range. The directed square root
kernel then rounds the root of this intermediate directly. Exact
results prefer floor((a + b) / 2).

## Harmonic mean

Let k be the smaller of a and b. Form the integer denominator
A × 10^(a−k) + B × 10^(b−k). Divide 2AB × 10^max(a,b) by this
integer in the destination context. This gives exactly 2xy / (x+y)
before the final rounding, with preferred exponent max(a,b).

When x ≤ y and their adjusted exponents differ by d, x/y < 10^(1−d).
At precision p write 2x = M × U by appending zeros to the coefficient
as needed for M to have at least p + 2 digits. U is a power of ten.
If d exceeds both p + 2 and the digit count of A plus one, M has at
most d − 1 digits. Thus

```text
H / U = M − Mx/(x+y)
0 < Mx/(x+y) < M × 10^(1−d) ≤ 1.
```

The integer part is M − 1, with at least p + 1 digits. The rest is
strictly positive and less than one. One context rounding with that
sticky bit handles even a midpoint just above H. This avoids aligning
a denominator across a very large exponent gap.

## Allocation-free BID and DPD means

The [word methods](../../crates/numkit/src/interchange/means.rs) take two
inputs of the same format and work in constant expressions. Use
`geometric_mean` and `harmonic_mean` for nearest rounding with ties to
even. Their `_round` variants take a rounding mode and return a value
and status. They follow the same domain, zero and preferred exponent
rules as the context methods.

For example, a direct product of two largest finite words would overflow.

```rust
use numkit::{Bid64, Rounding, Status};

const X: Bid64 = Bid64::MAX;
const G: (Bid64, Status) = X.geometric_mean_round(X, Rounding::Floor);
assert_eq!(G, (X, Status::EMPTY));
assert_eq!(X.harmonic_mean(X), X);
```

At precision p ≤ 70 the product has at most 140 digits. The geometric
mean takes its integer square root with a guard digit and retains a
sticky remainder until the destination exponent and precision cut.

For the harmonic mean the large-gap shortcut above applies whenever
d > p + 2. Otherwise each aligned coefficient has at most p + d
digits. The denominator has at most 2p + 3 ≤ 143 digits and twice the
product at most 141 digits. The [division kernel](../../crates/numkit/src/traits/integer.rs)
appends up to 19 digits per step for denominators through 135 digits
and up to 11 for wider denominators. Each remainder starts below the
denominator, so the scaled remainder stays below 10^154 < 2^512.
When digits are appended, the quotient has at most p + 2 digits.
All exponent gaps fit these fixed storage bounds.

[Word tests](../../crates/numkit/tests/word_means.rs) compare midpoint
decisions with integer inequalities, wide quotients with exact fractions
and both operations with the corresponding IEEE contexts.

## Context limits and checks

For nonzero inputs finite context precision and the sum of operand
digit counts are each limited to 100,000. When denominator alignment
is needed, the span from the lowest stored exponent to the highest
adjusted exponent may cover at most 100,000 digits. Check this before
shifting any coefficient. Exceeding a limit returns a quiet NaN and
`INSUFFICIENT_STORAGE`. Carry digits, arithmetic scratch, exact division
and final context clamping can require additional space.

[Tests](../../crates/numkit/tests/decimal_means.rs) check exact rational
harmonic means, square inequalities, ties in all ten modes, signed
zeros, traps, and operands at opposite global exponent limits.

## Arithmetic-geometric mean

[`Context::arithmetic_geometric_mean`](../../crates/numkit/src/math/means/agm.rs)
takes two operands with the same domain and positive zero rule. Equal
positive inputs return their common value rounded in the destination,
preferring the finer input exponent. These cases bypass iteration.

For distinct positive inputs let g be the smaller and a the larger.
Update both simultaneously to √(ga) and (g+a)/2. The geometric sequence
increases, the arithmetic sequence decreases and neither crosses the
other. Their difference at least halves each step because the new
geometric value is at least g. Thus their common limit is enclosed by
every pair.

Use a fixed decimal grid at each working width w. Its unit is
10^(adjusted(a)+1−w), so multiplying both inputs by the same power of
ten merely shifts the unit. Enclose each input by integer floor and
ceiling in grid units. Maintain two complete pairs of integers.

1. For the lower pair use the integer square root of the product and
   floor the sum divided by two.
2. For the upper pair increment the root when the product is not a
   perfect square and increment the quotient when the sum is odd.

The update is increasing in each coordinate. Hence both exact iterates
stay between their respective bounds. The lower geometric and upper
arithmetic coordinates enclose the common limit after any number of
steps. Each grid uses at most 64 steps and may stop when both pairs
are stationary.

Round the outer bounds in copies of the caller's context with fresh
flags. Accept only matching representations and conditions, including
`INEXACT`, with the rounded result strictly outside the enclosure.
This last check proves inexactness. All ten rounding modes are monotone
on positive numbers. Pre-rounding tininess and overflow each have a
single threshold, so matching endpoint conditions apply throughout.
Only agreed conditions reach the caller.

Start with the requested precision plus the adjusted exponent gap plus
16 digits, capped by the budget. On disagreement double the width up to
the budget and restart from the inputs. The explicit
`arithmetic_geometric_mean_with_limit` budget is capped at 100,000 grid
digits. Products may need twice that width, plus scratch space. Distinct
positive inputs require finite precision, a budget at least as large as
the requested precision and a gap strictly below the budget. Otherwise,
or if the bounds remain undecided, return a quiet NaN and signal
`INSUFFICIENT_STORAGE`.

[The MPFR generator](../../tools/decimal_agm.py) rounds both inputs, the
AGM and decimal conversion outwards. Both ends must agree on the libmpdec
result and conditions. [The tests](../../crates/numkit/tests/decimal_agm.rs)
exercise all ten rounding modes, inputs close to decision boundaries,
extreme common scales, exhaustion and traps. Regenerate on GNU/Linux
with `libmpfr.so.6` installed.

```sh
python3 -B tools/decimal_agm.py > crates/numkit/tests/decimal_agm.txt
cargo test --locked --features alloc --test decimal_agm
```

## Arithmetic-geometric mean on BID and DPD words

[`arithmetic_geometric_mean` and `arithmetic_geometric_mean_round`](../../crates/numkit/src/interchange/means.rs)
use the same format for both operands. The first rounds to nearest
with ties to even. The second takes a rounding mode and reports status.
Zero and equal positive inputs follow the context rules above.

For distinct positive inputs the [word iteration](../../crates/numkit/src/interchange/means/agm.rs)
uses two pairs of positive endpoints with independent decimal exponents.
Each endpoint has at most 77 significant digits. Its coefficient fits
in 256 bits and a pair's product fits in 512. This allows the full
exponent gap of every format. For the arithmetic coordinate, retain
81 leading positions of the sum, round any lost fraction outward,
then multiply by 5 and decrease the exponent by one. For the geometric
coordinate use the integer square root with a guard digit and sticky
remainder. Round both coordinates outward to 77 digits, adjusting the
exponent for any carry.

Distinct positive inputs have strictly unequal arithmetic and geometric
means. At every finite step the exact geometric iterate increases
strictly and the arithmetic iterate decreases strictly. The limit
therefore lies in the **open** interval between the lower geometric and
upper arithmetic bounds. This matters even for adjacent inputs with an
arithmetic mean exactly at a midpoint.

To round from the inside of each bound, write it as M × U with at least
p + 2 digits in M for a destination precision p. Use M with a positive
sticky fraction at the lower end and M − 1 with a positive sticky
fraction at the upper end. Even a borrow across a power of ten leaves a
guard digit. These fractions fix the one-sided projections, including
at ties and at the normal threshold. Require both projections to agree
on representation and conditions. Also require the result to lie
outside the open interval to prove inexactness.

After at most 64 simultaneous steps an unresolved result is a quiet
NaN with `INSUFFICIENT_STORAGE`. For example, let C = 18000000001 × 10^59
and take the 70-digit inputs C ± 6 × 10^34. The limit lies just above
C − 0.5. At 77 digits the bounds can settle floor and ceiling while
nearest rounding remains unresolved.

[Word tests](../../crates/numkit/tests/word_agm.rs) cover all ten modes,
signed zeros, exceptional values, adjacent inputs and the refusal above.
Regenerate the [directed MPFR cases](../../tools/word_agm.py) on GNU/Linux
with `libmpfr.so.6` installed.

```sh
python3 -B tools/word_agm.py > crates/numkit/tests/word_agm.txt
cargo test --locked -p numkit --no-default-features --test word_agm
```
