# Correct rounding of hyperbolic sine and cosine

With `alloc`, [`Context::sinh_certified` and `Context::cosh_certified`](../../crates/numkit/src/math/certified_exp/hyperbolic.rs)
use the caller's rounding mode. For example, at six digits with a maximum
adjusted exponent of two, exp(7) overflows. The two hyperbolic results
fit and round to 548.316 and 548.317 in nearest-even mode.

## Domain and limits

The domain includes the entire real line. Hyperbolic sine preserves the
sign of zero and infinity. Hyperbolic cosine maps either zero to one and
either infinity to positive infinity. Exact finite results respect the
context's exponent limits. NaNs propagate, with signaling NaNs quieted
and `INVALID_OPERATION` raised. These cases bypass the work limit.

For finite nonzero x set t = |x| and z = exp(t). Since t is nonzero
and algebraic, z is transcendental. An algebraic hyperbolic cosine
would make z a root of z² − 2 cosh(t) z + 1. The corresponding equation
for hyperbolic sine is z² − 2 sinh(t) z − 1. Thus both results are
transcendental and their decimal roundings must be inexact.

`sinh_certified_with_limit` and `cosh_certified_with_limit` accept a
budget in working decimal places, capped at the default 100,000.
Exact products and divisions may use twice the working digits plus
carry space. For finite nonzero x, an exact context, a budget below
the requested precision p or an unresolved decision at the cap yields
a quiet NaN with only `INSUFFICIENT_STORAGE`. Existing conditions
and the trap mask are preserved.

## Bounding the result

1. If t ≥ 3(emax + 2), exp(3) > 10 gives z > 10^(emax + 2).
   Even (z − 1/z)/2 exceeds 10^(emax + 1). Use the destination
   overflow rule with the sign of the result.
2. Otherwise obtain [directed bounds for z](certified-exp.md#enclosing-a-finite-result)
   at w working places. Both endpoints are at least one. The functions
   (z − 1/z)/2 and (z + 1/z)/2 increase on this domain, so evaluate
   them at the corresponding endpoints.
3. For an endpoint m × 10^e with d digits in m, divide 10^(w + d)
   by m and use exponent −e − w − d. Round the quotient down for
   a lower bound on the reciprocal and up for an upper bound.
   For cosine use the lower reciprocal at the lower endpoint and
   the upper reciprocal at the upper endpoint. For sine reverse
   these two rounding directions because the reciprocal is subtracted.
4. Multiply each coefficient by five and decrement each exponent
   to halve both terms exactly. For negative x, negate both terms
   for hyperbolic sine. This swaps the order of the two bounds.
   Round the sum or difference once in a copy of the destination
   context. Reject attempts with |e| > 2 × `MAX_EXPONENT` before
   aligning. Since d ≤ w + 1, the exponent gap |2e + w + d|
   otherwise fits in an `i64`.
5. Apply the [exponential decision rule](certified-exp.md#decision-and-conditions).
   Require agreement on encoding and flags including `INEXACT`.
   Reject NaNs and failed calculations. The endpoint signs agree,
   so the same argument for tininess and overflow applies on either
   side of zero. Only the final flags reach the caller.

Start at p + 16 + |a| places, where a is the adjusted exponent of x,
and double on disagreement, respecting the cap. If a ≤ −budget after
the shortcuts below, the reduced argument is smaller than a working
unit even at the cap. The lower bound on z stays exactly one, giving
an exact endpoint that cannot certify the result.

## Corrections at zero

For 0 < t < 1/2, Taylor's theorem and cosh(1/2) < 2 give
0 < sinh(t) − t < t³ and 0 < cosh(t) − 1 < t².
Each of the following tests implies t < 1/2.

- For hyperbolic sine, use the correction to t when
  3(a + 1) ≤ min(q, a − p − 1), with q the input exponent.
- For hyperbolic cosine, use the correction to one when
  2(a + 1) ≤ −p − 1.

Keep p + 2 significant digits of the leading magnitude. The positive
correction is smaller than both the original quantum and the last kept
unit. Any omitted input fraction leaves at least one original quantum
before the next kept unit. Thus the corrected value has exactly the
same leading digits and a strictly positive remaining fraction.
A sticky bit suffices, including for directed rounding and tininess.

## Independent checks

The [generator](../../tools/certified_hyperbolic.py) uses directed
MPFR `sinh` and `cosh` directly, evaluating both endpoints on one side
of zero. Libmpdec must agree on the value and flags across the bounds
in every mode. The [tests](../../crates/numkit/tests/certified_hyperbolic.rs)
also exercise signed zeros, directed overflow, tight work budgets,
large exponent gaps, near-zero cancellation and repeated traps.

```sh
python3 -B tools/certified_hyperbolic.py > crates/numkit/tests/certified_hyperbolic.txt
cargo test --locked --features alloc --test certified_hyperbolic
```
