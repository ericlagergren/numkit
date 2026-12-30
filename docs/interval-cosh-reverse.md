# Reverse hyperbolic cosine on Decimal intervals

The [reverse methods](../crates/numkit/src/interval/inverse/decimal/reverse_cosh.rs)
on `ExtendedInterval<Decimal>` enclose all real x with cosh(x) in a
target interval C. The optional domain X limits x. The hull operations
implement the set semantics of `coshRev` and `coshRevBin` tested by
ITF1788. The pair operations expose the two possible components.

| Method | Result |
| --- | --- |
| `c.cosh_rev_with(&mut cx)` | Hull over the entire real line |
| `c.cosh_rev_in_with(&x, &mut cx)` | Hull over X |
| `c.cosh_rev_to_pair_with(&mut cx)` | Ordered components |
| `c.cosh_rev_to_pair_in_with(&x, &mut cx)` | Ordered components over X |

Every valid result has decoration `Trv`. One component is followed by
the empty interval. No solution gives two empty intervals. Either NaI
yields two NaIs, even if the other input is empty.

## Geometry and order

Discard target values below one. If the remaining target is [a, b],
the two candidates are

```text
[−acosh(b), −acosh(a)] and [acosh(a), acosh(b)].
```

An unbounded upper target gives two rays. Work in magnitudes on each
side of zero. On the negative side the original upper domain endpoint
is nearer to zero. Clip both candidates to X before taking the hull or
rounding any result. A target containing one joins the two sides when
both survive. The target [1, 1] gives [−0, +0] on the whole line and
preserves the sign of a singleton domain zero.

For example, acosh(1.25) = ln(2). At precision two a positive solution
for C = [1.25, 1.25] has enclosure [0.69, 0.70]. Neither singleton
domain [0.69, 0.69] nor [0.70, 0.70] contains the solution.

## Precision and limits

Compare each retained domain magnitude r against acosh(t) with the
[directed inverse kernel](../crates/numkit/src/interval/inverse/decimal.rs).
The comparisons with zero or acosh(1) are exact. Otherwise compute
lower and upper bounds L and U in a private context. Only r < L or
r > U proves strict separation. An endpoint equal to a rounded bound
requires refinement. Double the comparison precision from 16 through
`Context::MAX_PRECISION` while representable within available storage.
An unresolved comparison or kernel failure returns `Range`
and raises `INSUFFICIENT_STORAGE`. Scratch rounding flags are private.

Only after every comparison succeeds are the selected endpoints rounded
outward. Reflection reverses the rounding direction. Retained domain
boundaries use `Context::round`. A selected inverse boundary must fit
the exponent range and working precision of `Interval::acosh_with`.
For t > 1, this requires a finite precision and enough room for the
guard digits under `Context::MAX_PRECISION`. Exact contexts can accept
a clipped hull even when its two-component representation would
require irrational inner boundaries.

Rounding can extend an enclosure beyond X. A strictly positive gap
stays represented by two components even if underflow brings their
rounded inner bounds to zero.

The [tests](../crates/numkit/tests/extended_reverse_cosh.rs) cover
clipping, signed zero, rays, exact contexts, status propagation,
high-precision enclosures and tight comparisons near one.

```sh
cargo test --locked -p numkit --features alloc --test extended_reverse_cosh
```
