# Shifted binary logarithms

[`binary::Context::log2p1` and `log10p1`](../../crates/numkit/src/binary/float/math/shifted.rs)
round log₂(1+x) and log₁₀(1+x). The `Float` methods use the default
context. Both preserve signed zero and positive infinity. At −1 the
result is negative infinity with `DIVISION_BY_ZERO`. Smaller arguments
are invalid. NaNs follow the usual binary propagation rules.

## Exact powers and sparse inputs

If log_b(1+x) = m/n in lowest terms, then (1+x)^n = b^m. Comparing
powers of two in these rationals gives n dividing m, since both bases
have exactly one factor of two. Thus an exact rational answer is an
integer. The dyadics 2^k − 1 and 2^−k − 1 have k one bits in their
normalized significands. For base ten a negative k would leave a factor
of five in the denominator. For a positive k, remove all factors of two
from the odd integer input plus one, then compare the remaining odd
part with 5^k. Only compute the power when this part has more than 2k
bits. This bounds its size by the input width.

For x = b^k and k > p + 5, the correction to k is positive and less
than 2^(1−k), since ln(1+t) < t for positive t and ln(b) > 1/2.
This is below 2^(−p−4). At a positive integer, the distances to
distinct binary grid points and midpoints at p bits are at least
2^(−p−1), even next to a power of two. Rounding just above k preserves
the direction of the correction, including when k is itself a midpoint.

## Directed bounds

The [series shared with logaddexp](binary-logaddexp.md) uses

```text
z = |t|/(2+t)
S = 1 + z²/3 + z⁴/5 + …
ln(1+t) = 2t S / (2+t).
```

For −1/2 ≤ t ≤ 2, z ≤ 1/2. Compute lower and upper bounds with
directed arithmetic. The omitted tail starting at z^(2j) is bounded
by twice that power since the successive ratios are at most 1/4.
For −1/2 < x < 1, take t = x. In the leading factor use the
normalized significand of |x|, restoring its power of two only in
the final projection. This keeps precision near underflow.

Otherwise write 1+x = 2^k (1+t). For x ≥ 1 take k as the leading
binary exponent of x and t = (x · 2^−k − 1) + 2^−k. Directed
addition keeps a sticky bit for the distant term. For −1 < x ≤ −1/2
the exponent of x is minus its significand width. Compute 1+x by
integer subtraction at that width and normalize it. Both reductions
have 0 ≤ t < 2.

Use k ln(2) + ln(1+t) in the reduced case. Obtain ln(2) and
ln(10) = 3 ln(2) + ln(5/4) from the same series. Multiplication by a
negative k reverses the bounds on ln(2). Division by a positive
interval uses its lower endpoint for a negative lower numerator
and its upper endpoint for a positive one.

Round both endpoints to the destination with private flags. Accept
only identical results and flags including `INEXACT`, since every
remaining answer is irrational. Double the working precision from
p + 32 bits up to `binary::Context::MAX_PRECISION`. A series requested in `UNLIMITED`,
no room for a guard bit, or failure to separate a boundary within
that budget gives NaN with `INSUFFICIENT_STORAGE`.

## Verification

The [generator](../../tools/binary_shifted_logs.py) brackets 50
answers strictly between adjacent 410-bit dyadics with Arb and
cross-checks with MPFR. The [tests](../../crates/numkit/tests/binary_shifted_logs.rs)
check both endpoints and the implementation in ten modes at five
precisions, including narrow exponent limits. Additional cases cover
exact powers through exponent 4096, storage refusal, signed zeros,
traps and exponents near the binary limits.

```sh
python3 tools/binary_shifted_logs.py | diff -u crates/numkit/tests/binary_shifted_logs.txt -
cargo test --locked -p numkit --features alloc --test binary_shifted_logs --test binary_logaddexp
```
