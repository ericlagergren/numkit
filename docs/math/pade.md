# Exact Padé approximation at zero

For a rational-coefficient polynomial f and nonnegative integers m and n,
[`RationalPolynomial::pade`](../../crates/numkit/src/polynomial/rational/series.rs)
matches the first N = m + n + 1 coefficients of f by a ratio P/Q.

- deg P ≤ m, deg Q ≤ n and Q(0) = 1.
- Q f − P is divisible by xᴺ.
- P and Q have no common nonconstant factor.

This is a local statement. To use a Taylor expansion of a function, supply
all coefficients through degree m + n, including zeros. Missing terms count
as zero. On a closed interval use
[`quotient_error_bounds`](uniform-error.md#rational-approximants) to check
for denominator zeros and bound the error against the input polynomial.
Bound any omitted Taylor tail separately.

For example, matching 1 + x + x²/2 at m = n = 1 gives (1 + x/2)/(1 − x/2).
The maximum absolute difference on [0,1] is 1/2. On [0,2] the denominator
vanishes at the right endpoint, so the error check returns `DivisionByZero`.

## Why the Euclidean steps work

Write F for the part of f of degree below N. Every pair (P, Q) satisfying
the divisibility condition is a polynomial combination of (xᴺ, 0) and
(F, 1). Start with these two rows. Divide the first numerator by the
second. Subtract the quotient times the second row from the first, then
exchange the rows. This invertible operation replaces the second numerator
by the remainder and leaves the row determinant equal to ±xᴺ.

Stop as soon as the current numerator has degree at most m or vanishes.
The previous numerator has degree at least m + 1. At each step the
denominator degree increases by the quotient degree. These increments
telescope to N minus the degree of the previous numerator, hence the
current denominator has degree at most n.

For any other matching pair (A, B) within the degree limits, P B − A Q
is divisible by xᴺ and has degree below N. It therefore vanishes. Since
the two rows are still a basis, (A, B) must be a polynomial multiple of
the current row. If Q(0) vanishes, no normalized solution exists. Dividing
out a power of x could lose a required coefficient. Otherwise normalize
both outputs by Q(0). Any common factor would divide the determinant
±xᴺ and also Q, so it must be constant.

## Limits and checks

The matched length N must fit in `usize`. Higher input terms are skipped
before copying. If the retained polynomial has degree at most m, it is
already a solution with Q = 1. Otherwise the first Euclidean row needs
N + 1 coefficients for xᴺ. An unrepresentable length or failure to reserve
this buffer gives `Range`. The remaining numerators only decrease in
degree and every denominator product has degree at most n.

The algorithm retains a linear number of rational values whose bit sizes
depend on the input and intermediate cancellations. Polynomial and integer
arithmetic can still exhaust memory. Limit orders and coefficient sizes
when processing untrusted inputs.

The [tests](../../crates/numkit/tests/pade.rs) check reduced forms, degree
drops, no-solution cases, geometric sums through 513 coefficients,
order overflow and all 729 systems formed by
taking five coefficients from {−1, 0, 1}, n = 2 and m in {0, 1, 2}.
The independent consistency check compares the ranks of the two equations
for the denominator with and without their right hand side.

```sh
cargo test --locked --features alloc --test pade --test polynomial_series
```
