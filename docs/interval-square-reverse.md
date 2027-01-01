# Reverse square on decimal intervals

The [reverse square methods](../crates/numkit/src/extended/reverse_square.rs)
on `ExtendedInterval` enclose real values x whose squares belong to a
target interval C. The optional interval X restricts x. All 21 bounded
endpoint formats work without allocation. `Decimal` requires `alloc`.
These are the hull operations of `sqrRev` in IEEE 1788-2015 plus
two methods that expose the components.

| Bounded | Decimal | Result |
| --- | --- | --- |
| `c.try_square_rev()` | `c.square_rev_with(&mut cx)` | Hull |
| `c.try_square_rev_in(x)` | `c.square_rev_in_with(&x, &mut cx)` | Hull in X |
| `c.try_square_rev_to_pair()` | `c.square_rev_to_pair_with(&mut cx)` | Components |
| `c.try_square_rev_to_pair_in(x)` | `c.square_rev_to_pair_in_with(&x, &mut cx)` | Components in X |

Every valid result has decoration `Trv`. A single component is followed
by the empty interval. No solution gives two empty intervals. A NaI
operand takes precedence over empty and yields NaI in both slots.

## Exact components

Discard negative target values. If nothing remains, the preimage is
empty. For a remaining target [a, b] the two candidates are

```text
[−√b, −√a] and [√a, √b].
```

An absent upper bound gives two rays. When a is zero the candidates
join at zero and form a single interval. With a strictly positive a the
gap is real, even if underflow brings the rounded inner bounds to zero.
The pair preserves this distinction.

Intersect each component with X before forming a hull or rounding any
root. For example, when C = [2, 2], two-digit outward bounds for √2 are
1.4 and 1.5. Neither point alone is a solution. The domain [1.41, 1.42]
does contain the positive solution, so its two-digit enclosure is
[1.4, 1.5]. Rounding can widen the result beyond X.

## Comparisons and limits

On the nonnegative side compare x with √t by comparing x² with t.
The negative side reverses this ordering. Different signs settle the
comparison immediately. Only surviving boundaries require rounding.

### Bounded endpoints

The [bounded comparison](../crates/numkit/src/extended/reverse_square/bounded.rs)
uses the exact 512-bit product of two magnitudes of at most 256 bits.
For nonzero inputs first compare adjusted exponents. An extreme scale
gap never causes a shift by that gap. Equal leading positions require
at most 154 decimal digits of alignment, the maximum length of a
squared endpoint coefficient. The fused subtraction keeps 157 positions,
or 81 when both coefficients fit in 256 bits. This preserves the sign
even when the last decimal place decides the comparison.

A required finite root must fit as a directed positive magnitude
before reflection. An unrepresentable magnitude returns `Range`.
A retained domain endpoint needs no conversion, including a signed
fixed-point minimum. On a coarse grid, two components can round to
touching intervals.

### Decimal endpoints

If x has adjusted exponent e, its nonzero
square has adjusted exponent 2e or 2e + 1. Only overlapping exponent
ranges need an exact product. Compute it at most once per domain
endpoint using the unrounded product of the decimal fused arithmetic.
This step leaves caller rounding and flags unchanged.

A required exact product accepts at most `Context::MAX_PRECISION / 2` digits
in the original coefficient, including trailing zeros. This bounds
the temporary by `Context::MAX_PRECISION` digits. An inconclusive comparison
returns `Range` and raises `INSUFFICIENT_STORAGE`.

Round only the retained outer boundaries for a hull. A pair additionally
needs its retained inner boundaries. For C = [2, 4] the unrestricted
hull [−2, 2] is exact even though the pair needs irrational roots.
The context must represent each selected finite boundary. An irrational
root in an exact context gives `Invalid`. Overflow gives `Range`.

## Tests

The [bounded tests](../crates/numkit/tests/extended_reverse_square_bounded.rs)
cover every endpoint format, scale extremes and cancellation in the
150th decimal place. Both those and the
[Decimal tests](../crates/numkit/tests/extended_reverse_square.rs) check
3,827 target and domain pairs by testing forward squares on a grid.
Their exact finite boundaries are integers. The tests also cover
irrational clipping, rays, signed zeros, underflow and overflow.

```sh
cargo test --locked -p numkit --no-default-features --test extended_reverse_square_bounded
cargo test --locked -p numkit --features alloc --test extended_reverse_square
```
