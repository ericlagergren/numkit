# Directed logarithms with an arbitrary base

`x.log_base_round(b, mode)` returns the rounded value of log to base `b` of
`x` and the flags for this operation. The operands may use either BID or
DPD at the same width. The result uses the encoding of `x`. Generic code
can use `DecimalExpRound`. The method `cx.log_base(x, b)` applies the
rounding mode of an `InterchangeContext` and records its sticky flags.
The existing guarded `try_log` API is unchanged.

The [implementation](../crates/numkit/src/interchange/transcendental/log_base.rs)
checks NaNs first, preferring the first signaling operand, then the first
quiet operand. It preserves the sign and payload and raises
`INVALID_OPERATION` when quieting a signaling NaN. Otherwise the base
must be finite, positive and different from one. An invalid base or a
strictly negative argument gives quiet NaN with `INVALID_OPERATION`.

| Argument | Base above one | Base below one | Flags |
| --- | --- | --- | --- |
| Either zero | −∞ | +∞ | `DIVISION_BY_ZERO` |
| One | +0 | +0 | None |
| +∞ | +∞ | −∞ | None |

## Exact classification

For the remaining inputs the result is rational precisely when
`x^d = b^n` for nonzero integers `n,d`. Write `x = 2^u 5^v A` and
`b = 2^s 5^t B` with positive integers `A,B` coprime to ten. The decimal
exponents add to both prime counts. No large power of ten is materialized.

* If both residuals equal one, choose `n/d` from `u/s` or `v/t` with
  a nonzero denominator. If only one equals one, equality is impossible.
* Otherwise the residuals must be positive powers of a common integer,
  by unique factorization. Divide the larger by the smaller, rejecting
  a nonzero remainder. This subtracts the exponents of any such common
  integer. Keep the original residuals as products of powers of the two
  current integers. At equality the sums of the exponents in these two
  products give `n,d`.

Each division at least halves one integer. Both integers stay above one,
so the exponent sums stay below 234 for 70-digit coefficients. The prime
counts have magnitude below 1,574,000 and both cross checks
`u*d = s*n` and `v*d = t*n` fit in signed 64 bits. On success, integer
division yields the decimal quotient with guard digits and an exact
remainder test. A single rounding step handles terminating and repeating
quotients and their flags.

## Interval proof and work limits

All other answers are irrational. The [binary kernels](../crates/numkit/src/elementary/kernel.rs)
first enclose the quotient of the two logarithms in two, three or five
64-bit words. The [rounding test](../crates/numkit/src/elementary/approx.rs)
rejects intervals near an integer or midpoint in units of the last digit.

If this fails, compute separate bounds for both absolute logarithms.
The sign is negative exactly when the operands lie on opposite sides
of one.

* For `z = m × 10^j` with `1 ≤ m < 10`, the
  [logarithm bound](../crates/numkit/src/interchange/transcendental.rs)
  has width at most `(4096 + |j|) × 10^-128`. The mantissa is exact
  on this scale. Each copy of ln(10) adds one unit of uncertainty.
* At `0 < |z−1| < 10^-16`, retain the exact distance and its decade.
  The [small argument series](../crates/numkit/src/elementary/small.rs)
  bounds `ln(1+h)/h` for `h = z−1` within 64 units of `10^-150`.
  Multiplying by the normalized distance costs at most a factor of ten
  and one unit for truncation, giving a radius of 641 units.

Write the resulting magnitudes as intervals `A × 10^(e−150)` and
`B × 10^(k−150)`. Shifting both endpoints together by exact powers of ten
puts the lower endpoints in `[10^150, 10^151)`. Outside the small argument
case the absolute logarithm exceeds `10^-16/2`, so at most 39 shifts are
needed from the 128-place scale. In both cases the upper endpoints stay
below `2 × 10^151`. The quotient lies between

```
floor(A.lo × 10^150 / B.hi) × 10^(e−k−150)
 ceil(A.hi × 10^150 / B.lo) × 10^(e−k−150)
```

Products need at most 302 decimal digits in 1024 bits. Both quotients
fit the 512-bit rounding input. Even for decimal256 every nonzero
logarithm magnitude lies between `10^-71` and `4 × 10^6`. The quotient
is normal even within the exponent range of decimal32.

If both signed endpoints round to the same representation with matching
range flags, the operation returns that value and `INEXACT | ROUNDED`.
An unresolved interval gives quiet NaN with `INSUFFICIENT_STORAGE`.
For example, take decimal256 inputs `x = 2 + h`, `b = 4 + 4h` with
`h = 10^-69`. Since `x² = b + h²`, the answer lies just above one half.
The interval proves the nearest result but leaves ceiling unresolved.

The operation uses fixed storage. On x86-64 Linux a release build with
default features disabled touched 11,696 bytes of a prefilled pthread
stack during a sample including the case above, decimal256 exponent
extremes and an exact quotient. The empty thread touched 6,392 bytes.
These measurements depend on the compiler and call site.

## Verification

The [vector generator](../tools/log_base.py) rounds both inputs and
their natural logarithms outward with 1536-bit MPFR, then divides at
all four corners in each direction. It accepts a case only if both
endpoints agree under independent libmpdec rounding for every mode.
The [tests](../crates/numkit/tests/log_base.rs) run 2,000 comparisons
across all ten formats, plus mixed encodings, exact cases, exceptional
values, repeated traps and the unresolved boundary.

```sh
python3 -B tools/log_base.py | diff - crates/numkit/tests/log_base.txt
cargo test --locked --test log_base
cargo run --locked --manifest-path tools/noalloc/Cargo.toml --features count
```
