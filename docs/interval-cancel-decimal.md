# Decimal interval cancellation

The [cancellation methods](../crates/numkit/src/interval/cancel/decimal.rs)
on `Interval<Decimal>` and `ExtendedInterval<Decimal>` recover an interval
operand when a sum or difference is known. For example, if adding
[10, 11] gave [11, 14], the missing operand was [1, 3]. Subtracting all
independent pairs of values would instead cover [0, 4].

For finite X = [a, b] and Y = [c, d], the exact solutions are

| Call | Equation | Solution before rounding |
| --- | --- | --- |
| `x.cancel_sub_with(&y, &mut cx)` | Z + Y = X | [a − c, b − d] |
| `x.cancel_add_with(&y, &mut cx)` | Z − Y = X | [a + d, b + c] |

These intervals are ordered precisely when b − a ≥ d − c. The
calculation tests that condition on the original endpoints before
rounding or computing either solution.

## Width comparison

The [signed sum comparison](../crates/numkit/src/ball.rs) reads four
finite coefficients directly, with signs chosen for b − a − d + c.
After processing a decimal position each remaining suffix has magnitude
strictly below one unit there. A prefix with magnitude at least four
therefore fixes the sign. If the next position has no digits from any
operand, even a prefix of magnitude one suffices since all four suffixes
together contribute less than 0.4 units. With zero prefix the comparison
can skip directly to the next occupied position.

This uses constant auxiliary storage and time bounded by the stored
digit counts, independently of the exponent gaps. It needs no rounding
context and sets no flags.

## Results and limits

A wider Y gives `ConversionError::Invalid` for finite intervals. For
extended intervals the rules match `try_cancel_sub` and `try_cancel_add`
on bounded endpoint formats.

| Extended operands | Result |
| --- | --- |
| Either NaI | NaI |
| X empty and Y empty or bounded | Empty |
| Any other empty or unbounded case | Entire line |
| Finite X and wider finite Y | Entire line |
| Other finite operands | Outward enclosure of the solution |

All valid extended results have decoration `Trv`. Round the lower
solution endpoint toward minus infinity and the upper toward plus
infinity. A lone zero does not impose its exponent on a nonzero
partner. Two zeros retain the signed arithmetic conventions.
Accumulate final status without changing the supplied mode or traps.
A required finite bound can overflow or exhaust the arithmetic storage
budget, including a very wide exact sum. Such a failure returns `Range`.

The [tests](../crates/numkit/tests/interval_cancel_decimal.rs) check
mixed scales, exponent extremes, long carry chains, signed zeros,
empty and unbounded operands, underflow, overflow and exact budgets.

```sh
cargo test --locked -p numkit --features alloc --test interval_cancel --test interval_cancel_decimal
```
