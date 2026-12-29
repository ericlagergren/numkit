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

## Storage and checks

When denominator alignment is needed, ask the allocator for the span from
the lowest stored exponent to the highest adjusted exponent before
shifting any coefficient. A refusal returns a quiet NaN and
`INSUFFICIENT_STORAGE`. In a context of finite precision the large-gap
shortcut keeps this span within the digits of the operands and the
context.

[Tests](../../crates/numkit/tests/decimal_means.rs) check exact rational
harmonic means, square inequalities, ties in all ten modes, signed
zeros, traps, and operands at opposite global exponent limits.

## Signed fixed and runtime scales

The five `Fixed*` widths, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal` provide const
`checked_geometric_mean(other, mode)` and
`checked_harmonic_mean(other, mode)`. These accept two operands
of the same type and need no allocation. Runtime scales may differ.
A negative nonzero operand returns `ConversionError::NonFinite`
even if the other operand is zero. For valid pairs, either zero gives
positive zero at the declared scale or scale zero for a runtime format.

The exact means are between their inputs. The fixed types round once
at the declared scale. For runtime formats, exact results use the
preferred exponents from the formulas above, extending to the necessary
scale for terminating quotients and reducing scale when needed to fit.
An inexact result uses the finest fitting scale. Each candidate rounds
directly from the intermediate.

### Workspace and rounding

The [checked kernel](../../crates/numkit/src/fixed/means.rs) uses
the full coefficient product. Each positive coefficient has at most
255 bits and 77 digits. The product and twice the product fit in 512
bits. The geometric mean uses the
[guarded integer root](../../crates/numkit/src/bounded/root.rs)
with precision 77 and a sticky remainder.

For the harmonic mean, handle equal scales with the guarded quotient
of the doubled product by the coefficient sum, which fits in 256 bits.
For unequal scales with adjusted-exponent gap d ≤ 79, let w denote
the number of digits of the larger aligned coefficient. Then
w ≤ 77+d ≤ 156. The aligned sum has w or w+1 digits. Extend the doubled
product to w+79 digits, at most 235, and perform a single 1024-bit
integer division. This needs no division of either operand first.
The quotient has at least 78 significant digits.
When the remainder is zero remove padding up to the preferred exponent.
Otherwise carry the positive remainder as a sticky bit.

For d ≥ 80, use the large-gap identity above with 79 digits in M.
Then M × 10^(1−d) < 1. Decrement M and mark a positive tail, retaining
at least 78 digits even when M is a power of ten. The storage cost
is independent of d, including opposite signed 32-bit scale limits.

### Verification

The [reference generator](../../tools/fixed_means.py) uses rational
arithmetic and integer square-root inequalities to decide midpoint ties.
It handles the largest scale differences by bounding the strictly
positive loss from twice the smaller magnitude. [Tests](../../crates/numkit/tests/fixed_means.rs)
compare coefficients and scales in both argument orders under all ten
modes, including neighboring maximum coefficients and gaps of 78 to
81 decades.

```sh
python3 -B tools/fixed_means.py | diff - crates/numkit/tests/fixed_means.txt
cargo test --locked -p numkit --no-default-features --test fixed_means
```

### Arithmetic-geometric mean at fixed and runtime scales

`x.checked_arithmetic_geometric_mean(y, mode)` is a const operation
on the same eleven formats. It shares the nonnegative domain and
positive zero rules above. Equal positive inputs return their common
value, preserving the finer runtime scale. Distinct inputs use the
finest fitting scale or the declared fixed scale.

[Time and heap measurements](../../tools/means/README.md) compare
all three means with decimal contexts at matched precision. They
include a 150-place scale gap for runtime formats.

The [iteration](../../crates/numkit/src/fixed/means/agm.rs) maintains
two pairs of positive coordinates. Represent each coordinate as
m × 10^e with 10^150 ≤ m < 10^151. Each input is exact on this
grid. Signed 64-bit exponents cover all sums and differences of
the adjusted input exponents, including opposite signed i32 scales.
From the **old** pair compute both means with downward rounding in
the lower pair and upward rounding in the upper pair.

- For the geometric mean use the integer square root of the product.
  If the exponent sum is odd, multiply the product by ten and decrease
  the exponent sum by one first. The product stays below 10^303,
  fitting in 1024 bits. Increase the upper root by one exactly when
  its square is too small. A root reaching 10^151 needs one directed
  division by ten to normalize.
- For the arithmetic mean round the smaller operand onto the coarser
  grid, then halve the sum with the same rounding direction. An
  exponent gap above 150 puts the aligned smaller operand strictly
  between zero and one working unit, so these are valid endpoints
  without forming a large power. The new significand is at least
  10^150/2 and below 10^151. If needed normalize by multiplying by ten.

Both operations are increasing in each operand. Thus the exact
iterates from distinct positive inputs strictly bracket their common
limit at every finite step, and the directed bounds still bracket
that limit. Approach the lower geometric and upper arithmetic
endpoints from inside when projecting. A positive sticky fraction
above the lower endpoint represents the right limit. Decrementing
the upper significand and setting the sticky bit gives the left
limit. Every relevant decimal grid point and midpoint lies on the
working grid, since even the predecessor of a power of ten retains
150 digits and at most 77 are needed to fit the destination.

Accept only a common coefficient and scale. Each rounding mode is
monotone for a fixed scale, and a scale that cannot fit the lower
projection cannot fit anything larger. After 64 inconclusive steps
return `ConversionError::Inexact`. Storage is constant, including
two pairs of normalized coordinates and arithmetic scratch space.

For an example where the budget matters, take B = 2 × 10^76 and
inputs B + 1 ± 2 × 10^38. The first exact geometric coordinate is
√(B² + 1). The second exceeds B + 1/2 because
(B + 1)²(B² + 1) > (B + 1/2)⁴. But the first lower coordinate
rounds to B and its next geometric iterate lies below the midpoint.
At fixed scale zero, the nearest modes refuse while the directed
modes decide.

The [generator](../../tools/fixed_agm.py) extends MPFR's exponent
range for the full i32 scale gap, then evaluates directed endpoints
and projects both with decimal rounding. The
[tests](../../crates/numkit/tests/fixed_agm.rs) cover both operand
orders, all ten modes, scale shifts, zero signs, domain checks and
the ambiguous midpoint.

```sh
python3 -B tools/fixed_agm.py | diff - crates/numkit/tests/fixed_agm.txt
cargo test --locked -p numkit --no-default-features --test fixed_agm
```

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
steps. Iterate each pair until its coordinates meet. The gap at least
halves in each step, plus one unit, and gaps of one or two units close in
the next two steps.

Before both operands share a grid, bring distant ones together with
directed floating steps of the same recurrence. Each step halves the gap
between their exponents.

Round the outer bounds in copies of the caller's context with fresh
flags. Accept only matching representations and conditions, including
`INEXACT`, with the rounded result strictly outside the enclosure.
This last check proves inexactness. All ten rounding modes are monotone
on positive numbers. Pre-rounding tininess and overflow each have a
single threshold, so matching endpoint conditions apply throughout.
Only agreed conditions reach the caller.

Start with the requested precision plus 16 digits. On disagreement double
the width and restart from the inputs. Products may need twice that width,
plus scratch space. By a theorem of Schneider the mean of distinct
positive algebraic numbers is transcendental, so it lies at no rounding
boundary and the refinement ends. Distinct positive inputs require finite
precision. An exact context, or an allocator that refuses the space,
returns a quiet NaN and signals `INSUFFICIENT_STORAGE`.

[The MPFR generator](../../tools/decimal_agm.py) rounds both inputs, the
AGM and decimal conversion outwards. Both ends must agree on the libmpdec
result and conditions. [The tests](../../crates/numkit/tests/decimal_agm.rs)
exercise all ten rounding modes, inputs close to decision boundaries,
extreme common scales, distant operands and traps. Regenerate on GNU/Linux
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
