# Binary log-sum-exp

With `alloc`, [`binary::Context::logaddexp`](../../crates/numkit/src/binary/float/math/logaddexp.rs)
rounds ln(exp(x)+exp(y)). The `Float` method uses the default binary
context. NaNs propagate first. A negative infinity is an identity,
including the sign of a zero operand. Positive infinity dominates.

## Positive correction

For finite a = max(x, y), b = min(x, y) and g = a−b ≥ 0, evaluate

```text
a + log(1 + exp(−g)).
```

The correction lies in (0, ln 2]. The result is irrational. Otherwise
write the inputs and result as integers over a common positive
denominator D. Clearing negative exponents would give a nonzero
polynomial equation in exp(1/D). This is impossible since exp(1/D)
is transcendental. In particular, zero and binary rounding boundaries
are excluded even when nearly equal terms cancel.

Enclose the gap with directed binary subtraction. If its lower bound
is at least twice `MAX_EXPONENT`, the positive correction is below
2^(−2·MAX_EXPONENT) since ln(1+t) < t and e > 2. This lies below both
the smallest input bit and the finest binary midpoint spacing. Round
from immediately above a, including when a is zero. This avoids shifts
proportional to a large exponent gap.

## Series and rounding

Halve the gap until its upper bound is at most 1/2. For the remaining
gap u, the series for exp(−u) has alternating terms of magnitude uʲ/j!.
Enclose each term using upward and downward arithmetic. The remainder
lies between zero and the next term with its sign. At w bits, include
only the outer endpoint of the first term below 2⁻ʷ, then undo the
halvings by squaring the positive interval. A zero gap gives one exactly.

For 0 ≤ t ≤ 1 put z = t/(2+t) and use

```text
ln(1+t) = 2z (1 + z²/3 + z⁴/5 + …).
```

The substitution increases with t. For each endpoint round the
denominator in the opposite direction from the quotient. The upper
bound on z is at most 1/2 even with rounding since the denominator
is at least two. At the first power z^(2j) with upper bound below
2⁻ʷ, drop the positive tail at the lower end. At the upper end, add
twice that power. A geometric series with ratio 1/4 suffices even
without the odd denominators. Keeping the leading factor 2z separate
avoids loss of relative accuracy for tiny corrections.

Add each correction endpoint to the original a in the destination
context. Replace an underflowed zero lower bound by the open side
immediately above a. Accept identical representations with matching
flags including `INEXACT`. Otherwise double w from p+32 bits up to
the binary precision limit, recalculating from the inputs. An exact
context with two finite operands or an unresolved result gives quiet
NaN with `INSUFFICIENT_STORAGE`. Work flags stay private.

## Verification

The [generator](../../tools/binary_logaddexp.py) uses python-flint
0.9.0 and gmpy2 2.3.2 with MPFR 4.2.2. It encloses the defining
expression in Arb at 1,800 bits and requires the MPFR result to
fall strictly inside each exported dyadic interval. For equal inputs
±2¹²⁰ the MPFR check uses x+ln 2 to stay within its exponent range.

The [tests](../../crates/numkit/tests/binary_logaddexp.rs) compare
the rounded [reference endpoints](../../crates/numkit/tests/binary_logaddexp.txt)
and flags for 30 input pairs at five precisions in all ten modes.
The cases include both sides of cancellation near −ln 2, unequal
inputs near zero, large gaps, gradual underflow and overflow. Additional
checks cover signed zeros, NaNs, infinities, sparse exponents and traps.

```sh
python3 -B tools/binary_logaddexp.py | diff -u crates/numkit/tests/binary_logaddexp.txt -
cargo test --locked --features alloc --test binary_logaddexp
```
