# Shifted binary exponentials

[`binary::Context::exp2m1` and `exp10m1`](../../crates/numkit/src/binary/float/math/shifted/exponential.rs)
round 2^x − 1 and 10^x − 1. The `Float` methods use the default context.
Both preserve signed zeros, propagate NaNs and map −∞ to −1 and +∞ to +∞.

## Powers and limits

Write x = m/n in lowest terms and let b be 2 or 10. A rational
b^x would satisfy (b^x)^n = b^m. Comparing powers of two gives
n dividing m, so x must be an integer. In particular all dyadic
results and rounding midpoints come from integer powers.

For b = 2, subtract one from a single bit with the given exponent.
The binary adder keeps guard and sticky bits across large gaps.
For b = 10 and positive integer x, the odd integer 10^x − 1 exceeds
2^(3x). When 3x ≤ p+1, form 5^x (at most 3x bits), supply x as its
binary exponent, then subtract one. For larger x the answer has more
than p+1 significant bits so it cannot be exact or a midpoint at
precision p. Negative integer powers of ten leave a factor of five
in the denominator. In an exact context these raise `INVALID_OPERATION`
as for a repeating quotient.

For x < −(p+5), the result lies strictly between −1 and −1+2^(−p−5).
The nearest distinct p-bit grid point or midpoint is at distance at
least 2^(−p−1) from −1. Rounding a small positive increment to −1
therefore handles every rounding mode, including tininess before
rounding if the minimum normal exponent is zero. For x ≥
`MAX_EXPONENT` + 1 the result exceeds the largest finite value and
the overflow midpoint even at `MAX_PRECISION`. These tests run before
any conversion to an integer or allocation of a power.

## Directed bounds

Otherwise |x| < 2^60. Write |x| = m 2^k with 1 ≤ m < 2. Reduce
using s = max(0, k+5) and v = |x| ln(b) 2^−s. This gives at most 64
squarings and 0 < v < 2 ln(10)/32 < 1/4. Enclose ln(b) by the
[shifted logarithm series](binary-shifted-logs.md) and compute

```text
F(v) = (exp(v) − 1)/v = 1 + v/2! + v²/3! + …
exp(v) = 1 + v F(v).
```

All terms are positive. The ratio to the previous term is at most
1/8, so an upper bound of twice the first omitted term covers the
whole tail. Stop when that term's upper bound is below 2^−w for w
working bits. Directed arithmetic encloses every retained term,
the sum and the tail.

If s = 0, form m ln(b) F(v) for positive x. For negative x divide
this factor by exp(v) and negate, using the lower denominator for
the larger magnitude. Restore the exponent k only at projection.
This preserves relative accuracy even near the subnormal limit.

For s > 0, enclose exp(v) or its reciprocal for negative x. Square
each positive endpoint s times in its rounding direction, normalizing
to [1, 2) first. Keep the exponent separate and guard its magnitude
at twice `MAX_EXPONENT` before doubling. This fits a signed 64-bit
exponent even for the last squaring of a power of ten. Project with
a single subtraction of one in the destination context. This avoids
premature overflow as well as double rounding.

The [shared refinement loop](../../crates/numkit/src/binary/float/math/shifted.rs)
starts at p+32 working bits and doubles up to `MAX_PRECISION`.
Each directed product uses at most two input significands of
`MAX_PRECISION` bits each. The projected endpoints must agree on
the representation and flags, including `INEXACT`. A series requested
in an exact context, lack of guard bits or exhaustion of the work
budget gives NaN with `INSUFFICIENT_STORAGE`.

## Verification

The [generator](../../tools/binary_shifted_exps.py) uses Arb to place
60 results strictly between adjacent 550-bit dyadics, cross-checking
each pair with MPFR. The [tests](../../crates/numkit/tests/binary_shifted_exps.rs)
project both bounds in ten modes at five precisions. Further cases
cover exact powers through exponent 4096, midpoints, sparse extremes,
underflow traps and both sides of the cutoff near −1.

```sh
python3 tools/binary_shifted_exps.py | diff -u crates/numkit/tests/binary_shifted_exps.txt -
cargo test --locked -p numkit --features alloc --test binary_shifted_exps --test binary_shifted_logs
```
