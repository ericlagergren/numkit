# Rational logarithms in binary

With `alloc`, [`binary::Context::log_base`](../../crates/numkit/src/binary/float/math/exp.rs)
recognizes rational answers before evaluating either logarithm. For
example, log₉(3) = 1/2 is exact even when rounding toward −∞. Away
from the special cases, one context division determines the value,
status and traps. In an unlimited context a repeating binary quotient
raises `INVALID_OPERATION`. Irrational answers use directed Real
logarithm bounds to certify the rounded result or report storage exhaustion.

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

The [Real classifier](../../crates/numkit/src/real/logarithms.rs)
separates the valuations of two and five. It applies the shared
[common-power test](certified-log.md#arbitrary-base) to the residual
integers when both are greater than one. The candidate ratio from
the residual integers must also agree with the valuations of two
and five. If both residual integers are one, the nonzero valuations
of the base supply the candidate ratio. The algorithm works on the
stored coefficients and never expands the binary exponents.

## Checks

The [binary tests](../../crates/numkit/tests/binary_log_base.rs)
generate pairs of powers of five different dyadic roots for every
pair of exponents from 1 through 16. Exact integer arithmetic brackets
each expected ratio on a 96-place binary grid. Both endpoints must
round identically including status. Three contexts and ten modes
give 38,400 comparisons, including ties and range limits. Further
cases cover signed zeros, invalid repeating quotients, large odd
coefficients and sparse exponents whose cross products differ by one.

```sh
cargo test --locked -p numkit --features alloc --test binary_log_base
```
