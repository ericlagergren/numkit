# Measuring and bisecting decimal intervals

With `alloc`, [finite decimal interval queries](../crates/numkit/src/interval/queries.rs)
use the precision and exponent range in the supplied `Context`.
The rounding rule of each query is independent of the caller's
rounding mode. Status flags accumulate and the trap mask is preserved.

| Call | Result |
| --- | --- |
| `x.magnitude_with(cx)` | Greatest absolute value, rounded upward |
| `x.mignitude_with(cx)` | Least absolute value, rounded downward |
| `x.abs_with(cx)` | Closed interval between those bounds |
| `x.midpoint_with(cx)` | Arithmetic midpoint rounded to nearest, ties to even |
| `x.radius_with(cx)` | Upper bound on the distance from the rounded midpoint |
| `x.bisect_with(cx)` | Two closed intervals sharing a strictly interior midpoint, if available |

The absolute extrema are selected before rounding. Ties keep the lower
endpoint's scale. When the interval contains zero the least magnitude
is positive zero. An endpoint discarded by an individual query cannot
cause overflow or inexact flags in that query.

## Midpoint and radius

For two different nonzero endpoints a and b, the midpoint uses a
single rounded sum of the exact products a·0.5 and b·0.5. Its preferred
exponent is one below the finer endpoint exponent. Neither a+b nor
b−a has to fit. If one endpoint is zero, halve just the other to avoid
padding an exact result to a distant zero's scale.

Let m be the resulting midpoint. The radius is the larger of m−a and
b−m, each rounded upward. With three significant digits, [100, 103]
has midpoint 102 and radius 2. A radius of 1.5 would miss 100.
A finite midpoint can therefore be useful even when the width
overflows. The radius itself must still fit.

If m lies outside the input, midpoint, radius and bisection all return
`ConversionError::Range`. This includes an unrepresentable singleton.
At two significant digits, [1.01, 1.02] contains no representable
point. At three digits its midpoint rounds to 1.02, so bisection
returns `Ok(None)`. A successful split keeps the two original outer
bounds exactly, even if their precision exceeds the caller's.

Each required arithmetic operation must fit the decimal context.
An exact caller can exhaust the storage budget aligning distant
nonzero endpoints. Storage failure and overflow return `Range` with
the corresponding status. Rounded callers can use widely separated
scales while retaining the contribution of tiny terms to ties.

## Verification

[The decimal tests](../crates/numkit/tests/interval_decimal_queries.rs)
use integer twentieths as an independent oracle for all 3,160
intervals with endpoints in tenths from −3.9 to 3.9. They also cover
subnormals, signed zeros, clamping, discarded endpoints and scale
differences up to twice the global exponent limit.

```sh
cargo test --locked --features alloc --test interval_decimal_queries --test interval_subdivision --test interval_round
```
