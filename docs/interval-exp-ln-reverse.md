# Reverse exponential and logarithm

The [reverse methods](../crates/numkit/src/extended/backward.rs) on
`ExtendedInterval<Decimal>` take an interval of target values C and
optionally a domain X. These are additional inverse-image operations
with the same decoration policy as reverse square.

| Method | Solutions enclosed |
| --- | --- |
| `c.exp_rev_with(&mut cx)` | x such that exp(x) ∈ C |
| `c.exp_rev_in_with(&x, &mut cx)` | x ∈ X such that exp(x) ∈ C |
| `c.ln_rev_with(&mut cx)` | x > 0 such that ln(x) ∈ C |
| `c.ln_rev_in_with(&x, &mut cx)` | x ∈ X and x > 0 such that ln(x) ∈ C |

Every valid result has decoration `Trv`. An empty target or domain
gives empty, except that NaI in either operand takes precedence.

## Positivity and closure

For reverse exp, intersect C with (0, +∞). If that intersection is
empty there is no solution. When it approaches zero, ln(C) has no
finite lower bound.

For reverse ln, intersect X with (0, +∞) before taking the closure.
Thus X = [0, 0] gives empty even for C = (−∞, +∞). The closure of
the complete positive solution set has lower endpoint +0.

Intersect the inverse image with X before rounding. For example,
at two decimal digits ln(2) lies between 0.69 and 0.70. Neither
singleton solves exp(x) = 2. A domain of [0.6931, 0.6932] contains the
solution and gives the rounded enclosure [0.69, 0.70]. The final
enclosure can extend beyond X.

## Order and work limits

Both functions increase strictly. For reverse exp, compare a finite
domain endpoint x with ln(t) for a positive target endpoint t. For
reverse ln, compare ln(x) with t instead of computing exp(t). This
avoids evaluating huge exponentials for discarded boundaries.

Exact zero and one cases and comparisons across zero follow from
ln(1) = 0 and monotonicity. For a positive finite decimal other than
one, the [certified logarithm](math/certified-log.md) returns inexact
directed bounds or signals failure. The comparison checks the inexact
flag. Consequently even equality with the downward bound proves a
point is strictly below the logarithm. The upward bound gives the
opposite strict test.

Scratch contexts start at 16 significant digits and double through
`Context::MAX_PRECISION` while representable within available storage.
Each logarithm uses `Context::ln_certified`. Failure to certify a bound
or to separate the operands within these limits returns `Range` and
raises `INSUFFICIENT_STORAGE`. Scratch rounding flags never enter the
caller's status.

Only after all order decisions succeed are the selected endpoints
rounded outward. A retained domain endpoint uses `Context::round`.
An inverse endpoint uses `ln_certified` or `exp_certified`. Exact contexts
accept exact endpoints and reject nontrivial logarithms and exponentials.
Overflow of a selected finite boundary gives `Range`. Missing endpoints denote
limits.

The [tests](../crates/numkit/tests/extended_reverse_exp_ln.rs) cover
strict comparisons, signed zero, open domains, near-one inputs, clipped
extremes, exact-context limits, high-precision enclosures and caller flags.

```sh
cargo test --locked -p numkit --features alloc --test extended_reverse_exp_ln
```
