# Reverse integer powers on decimal intervals

With `alloc`, the [reverse power methods](../crates/numkit/src/math/roots/reverse.rs)
on `ExtendedInterval<Decimal>` recover the real bases x for which xⁿ
belongs to a target interval C. Use an optional domain X to restrict x
before forming the hull. These methods cover the `pownRev` and
`pownRevBin` constraints of IEEE 1788 for every `i32` exponent, including `i32::MIN`.

| Call | Result |
| --- | --- |
| `c.pown_rev_with(n, cx)` | Hull over the real line |
| `c.pown_rev_in_with(n, &x, cx)` | Hull of the solutions in X |
| `c.pown_rev_to_pair_with(n, cx)` | Components in increasing order |
| `c.pown_rev_to_pair_in_with(n, &x, cx)` | Components in X in increasing order |

NaI propagates to every output. Otherwise an empty operand gives empty
outputs. All valid results carry `Trv`. The pair methods return one
empty interval after a single component and two empty intervals when
there is no solution.

## Components and limits at zero

For n = 0, the result is X if C contains one and empty otherwise. This
uses the interval convention 0⁰ = 1. For n ≠ 0, consider each sign of x
separately. Even powers require a nonnegative target. Odd powers preserve
sign. Zero joins the two branches precisely when n > 0 and both C and X
contain zero.

Negative powers exclude zero from both operands before taking closures.
For n = −2 and C = [4, 16], the two components are [−½, −¼] and [¼, ½].
Restricting x to [−⅛, ⅛] gives empty despite the unrestricted hull
covering that domain. With C = [1, +∞), the two closed enclosures meet
at signed zeros. The pair preserves both components even if closure or
underflow brings the inner bounds together.

## Exact clipping and rounding

Let k = |n|. To compare the magnitude of a finite domain endpoint x
with the inverse of a nonzero target endpoint t, compare |x|ᵏ with |t|
when n > 0 and |x|ᵏ·|t| with one when n < 0. For negative powers the
larger target magnitude gives the smaller inverse magnitude.

Adjusted exponents bound the product without forming it. A factor with
adjusted exponent a has magnitude in [10ᵃ, 10ᵃ⁺¹). The sums of those
exponents fit in a signed 128-bit integer. If these bounds overlap,
a comparison can require exact coefficient multiplication. The digit
bound is k times the digits of x, plus the digits of t for reciprocal
powers. If this bound exceeds `Context::MAX_PRECISION`, the comparison
returns `ConversionError::Range` and raises `INSUFFICIENT_STORAGE`.
Even a representable product can require substantial memory.

Only retained edges are rounded. The [scalar root operations](math/roots.md)
round each root or reciprocal root directly, reversing directions for
a negative result. Their precision and storage limits apply. A finite
bound overflowing the context gives `Range`. An exact context rejects
irrational roots and nonterminating reciprocals. A hull can still
succeed when only the discarded inner bounds need such roots. Status
flags accumulate in the caller without changing its rounding or traps.

## Evidence

The [tests](../crates/numkit/tests/extended_reverse_pown.rs) include
6,885 exact rational membership checks and both signs of an extreme
seventh-root case.

```sh
cargo test --locked --features alloc --test extended_reverse_pown --test decimal_roots
```

A separate comparison used 358 [ITF1788 vectors](https://github.com/JuliaIntervals/ITF1788.jl/blob/ecb6f58fdf0a3106931691f67463f6f75ebdad6a/src/itl/libieeep1788_rev.itl)
with exact binary64 inputs, 1,200 decimal digits and outward conversion
back to binary64. Of those, 354 matched and four gave an enclosure one
binary64 step tighter. All four used n = −7 with C = [0, 2⁻¹⁰⁷⁴] or
its reflection. The finite endpoint magnitude has significand
m = `0x1588cea3f093bd` scaled by 2¹⁰¹. The test verifies with integers
that (m·2¹⁰¹)⁷ < 2¹⁰⁷⁴ < ((m+1)·2¹⁰¹)⁷, so the next larger magnitude
would exclude a solution.
