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

## Limits and checks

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
