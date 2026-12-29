# Rational logarithms in binary

With `alloc`, [`binary::Context::log_base`](../../crates/numkit/src/binary/float/math/exp.rs)
recognizes rational answers before evaluating either logarithm. For
example, log₉(3) = 1/2 is exact even when rounding toward −∞. Away
from the special cases, one context division determines the value,
status and traps. In an unlimited context a repeating binary quotient
raises `INVALID_OPERATION`. Irrational answers still use the ordinary
logarithm series, with no new guarantee of correct rounding.

## Classification

Assume x and b are positive, finite and different from one. Write
x = A·2^e and b = B·2^f with odd positive integers A, B. For n > 0,

```text
log_b(x) = m/n  ⇔  x^n = b^m  ⇔  A^n = B^m and en = fm.
```

If A = B = 1, divide the signed exponents e/f. If exactly one is one,
the odd parts cannot match. Otherwise m must be positive and e and f
must have the same sign, including both zero. For coprime m and n,
unique factorization forces every prime count in A to be m times the
same count in a common root D, and likewise B = D^n. Conversely any
A = D^m and B = D^n yield the required ratio when en = fm. The cross
products fit in signed 128 bits because the exponents fit in signed
64 bits and the root powers are bounded by the input bit lengths.

## Common integer powers

The [shared test](../../crates/numkit/src/math/common_power.rs) also
serves [certified Decimal logarithms](certified-log.md#arbitrary-base).
Keep the original integers as a^p b^q and a^s b^t. Start at (a,b) =
(A,B) with the identity matrix of exponents. While a ≠ b, arrange
a > b > 1 by swapping columns as needed. Write u and v for their bit
lengths and set k = max(1, floor((u−1)/v)). If u = v, k = 1 and b < a.
Otherwise

```text
b^k < 2^(kv) ≤ 2^(u−1) ≤ a.
```

A common root implies that b^k divides a exactly, since its exponent
in the common root is strictly smaller. Reject a nonzero remainder.
Replace a by a/b^k and add k times the first column to the second,
preserving the original integers. At equality return m = p+q and
n = s+t. Throughout, each row sum is below the corresponding input
bit length since the two bases stay above one.

The power fits the larger input, and neither radix exponent affects
its size. All significands are below 2³² bits. For u > v,
k ≥ (u−1)/(2v) and v ≥ 2, so the division removes at least
k(v−1) ≥ (u−1)/4 bits. Equal widths cannot yield an exact division
of distinct inputs. Thus the total bit length falls by a fixed
fraction at every successful step.

## Checks

The [binary tests](../../crates/numkit/tests/binary_log_base.rs)
generate pairs of powers of five different dyadic roots for every
pair of exponents from 1 through 16. Exact integer arithmetic brackets
each expected ratio on a 96-place binary grid. Both endpoints must
round identically including status. Three contexts and ten modes
give 38,400 comparisons, including ties and range limits. Further
cases cover signed zeros, invalid repeating quotients, large odd
coefficients and sparse exponents whose cross products differ by one.
The [Decimal tests](../../crates/numkit/tests/certified_base.rs) also
exercise the unchanged 4,096-digit limit and both exponent extremes.

```sh
cargo test --locked -p numkit --features alloc --test binary_log_base --test certified_base
```
