# Real roots of decimal enclosures

With `alloc`, [finite and extended intervals](../crates/numkit/src/interval/roots.rs)
and [balls](../crates/numkit/src/ball/roots.rs) with `Decimal` endpoints
provide three methods.

| Call | Real image |
| --- | --- |
| `x.nth_root_with(n, cx)` | Real nth root, nonnegative for even n |
| `x.cbrt_with(cx)` | The degree-three case |
| `x.recip_nth_root_with(n, cx)` | Reciprocal of the real nth root |

The ordinary root increases on its domain. Its reciprocal decreases
on each sign branch, so the upper input gives the lower output and
vice versa. Each finite endpoint uses the appropriate directed
[scalar root](math/roots.md). In particular, the reciprocal root of 7
at degree three and two significant digits gives [0.52, 0.53].
Taking the reciprocal of the rounded cube root interval would give
[0.50, 0.53].

## Domain and decorations

Degree zero gives `Invalid` after NaI and empty propagation.
`Interval` and `Ball` reject a negative input to an even root with
`Invalid`. A reciprocal root over an otherwise valid set containing
zero gives `DivisionByZero`.

`ExtendedInterval` discards out-of-domain values before evaluating
any finite endpoint. If nothing survives, the result is empty.
Clipping any values, including zero for reciprocal roots, limits
the decoration to `Trv`. Otherwise the input decoration is retained.
An unbounded sign branch of a reciprocal root approaches signed
zero, included in the closed enclosure.

For odd n and an input spanning both signs, the reciprocal root
hull is the entire line. To keep the gap between the two rays,
use `x.recip_nth_root_split_with(n, cx)`. For instance, the
reciprocal cube roots of [−8, 64] occupy (−∞, −0.5] and [0.25, +∞).
The method returns the left ray and an optional right ray. If
closure or rounding makes the rays meet, it returns their hull
and no second interval. The hull method skips the two inner
endpoints, even if their calculation would fail in an exact
context or overflow the caller's exponent range.

## Balls and limits

Singletons use the original center. For a positive radius, first
check the domain exactly on the center and radius. Form outward
input endpoints with the full exponent range and up to four guard
digits, or exact arithmetic for an exact caller. If a nonzero
endpoint of a valid reciprocal input rounds to zero even there,
report `Range`. The final radius includes midpoint rounding error.

Each required finite nonzero scalar input has a degree limit of
1,024. Precision and integer work limits follow the
[scalar rules](math/roots.md#limits-and-verification), including
the 100,000-digit bound on scaled radicands and reciprocal numerators.
Work limits signal `INSUFFICIENT_STORAGE`. They and finite endpoint
overflow return `Range`. Exact contexts reject irrational roots
and nonterminating reciprocals. Arithmetic flags accumulate in
the supplied context without changing its rounding mode or traps.

## Verification

The [enclosure tests](../crates/numkit/tests/interval_decimal_roots.rs)
reuse all 52 directed MPFR root vectors for both interval types,
including overflow and subnormal cases. They also check pole clipping,
signed limits, guard precision, ball recentering and status flags.

```sh
python3 -B tools/decimal_roots.py | cmp - crates/numkit/tests/decimal_roots.txt
cargo test --locked --features alloc --test interval_decimal_roots --test decimal_roots
```
