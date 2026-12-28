# Reverse absolute value

For a target interval C, `absRev` asks which real x have an absolute
value in C. The optional domain X restricts x. The
[implementation](../crates/numkit/src/extended/absolute.rs) provides
the IEEE 1788-2015 hull operation and a pair variant that keeps a
possible gap around zero.

| Exact call on `ExtendedInterval<T>` | Result |
| --- | --- |
| `c.try_abs_rev()` | Hull over the real line |
| `c.try_abs_rev_in(x)` | Hull over X |
| `c.try_abs_rev_to_pair()` | Ordered components over the real line |
| `c.try_abs_rev_to_pair_in(x)` | Ordered components over X |

For C = [2, 4] the components are [−4, −2] and [2, 4]. With X = [−1, 3]
only [2, 3] survives. Intersecting X with the unrestricted hull
[−4, 4] would incorrectly admit values in the gap.

## Domains and endpoints

Discard the negative part of C. Reflect the remaining interval through
zero, joining the two sides when C contains zero. A target ending at zero
gives [−0, +0] on formats with signed zeros. Intersecting with a signed
singleton zero preserves its sign. An unbounded upper side gives rays
or the entire line.

The components are ordered from left to right. A single survivor comes
first, followed by empty. No solution gives two empty components. All
valid results have decoration `Trv`. NaI in either operand propagates to
both slots, even if the other operand is empty.

## Representability

The exact methods support all 21 signed bounded endpoint formats and,
with `alloc`, `Decimal`. They compare, intersect and reflect endpoints
without changing the scale. Only nonnegative magnitudes are reflected,
so no signed minimum ever needs a positive counterpart. In particular
the minimum signed 56-bit coefficient of `Compact64` and the minimum
signed coefficients of `Scaled*` are valid domain boundaries. Reflecting
their positive maxima keeps the original scale. The implementation
propagates any checked negation error.

With `alloc`, `ExtendedInterval<Decimal>` also provides
`abs_rev_with`, `abs_rev_in_with`, `abs_rev_to_pair_with` and
`abs_rev_to_pair_in_with`. These take a borrowed domain where applicable
and a final `&mut Context`. Only the retained boundaries are rounded,
outward, at the caller's precision and exponent limits. Rounding can
widen a result beyond X. Overflow of a finite retained bound returns
`Range`. Underflow can bring both inner bounds to zero. The pair still
has two components in that case.

The [tests](../crates/numkit/tests/extended_reverse_abs.rs) check
7,921 target and domain pairs by evaluating absolute values on a
negative-scale fixed-point grid. They also cover all signed endpoint
limits, runtime scales, signed zeros, NaI and Decimal status flags.

```sh
cargo test --locked -p numkit --no-default-features --test extended_reverse_abs
cargo test --locked -p numkit --features alloc --test extended_reverse_abs
```
