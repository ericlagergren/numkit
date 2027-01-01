# Certified Decimal inverse Gaussian functions

These [Context methods](../../crates/numkit/src/math/certified_exp/gaussian/inverse.rs)
require `alloc`. An answer certifies its representation and status for
the caller's precision, exponent range, clamp setting and rounding mode.

| Operation | Domain | Left endpoint | Center | Right endpoint |
| --- | --- | --- | --- | --- |
| `erf_inv_certified(x)` | [−1, 1] | −∞ | ±0 retains its sign and quantum | +∞ |
| `erfc_inv_certified(x)` | [0, 2] | +∞ | 1 maps to +0 | −∞ |
| `normal_inv_certified(p)` | [0, 1] | −∞ | 0.5 maps to +0 | +∞ |

NaNs propagate, with signaling NaNs quieted and invalid operation
raised. An argument outside the domain gives a quiet NaN with invalid
operation. Endpoints raise division by zero. The exact center values
undergo context rounding and clamping. These cases precede all limits.

## Exact reduction

Each interior case reduces to finding y > 0 such that erf(y) = d or
erfc(y) = t. The target lies in (0, 1/2]. Recover the result using a
sign and, for the normal quantile, a factor of √2.

| Input | Positive target | Restored result |
| --- | --- | --- |
| erf inverse | d = \|x\| if \|x\| ≤ 1/2, otherwise t = 1 − \|x\| | sign(x) y |
| erfc inverse | q = min(x, 2−x), t = q if q ≤ 1/2, otherwise d = 1 − q | sign(1−x) y |
| Normal quantile | q = min(p, 1−p), t = 2q if q ≤ 1/4, otherwise d = 2(1/2 − q) | sign(p−1/2) √2 y |

Only evaluate the reflected distance on the side that needs reflection.
All differences are between neighbors of comparable magnitude, using
exact arithmetic before taking a prefix. For instance, a probability
of 10⁻¹⁰⁰⁰⁰ uses twice that input directly. For a probability with
10,000 nines after its decimal point, subtract from one exactly and
then double that distance. This costs O(input digits) and the doubled
coefficient can take one additional digit. No allocation scales with
the exponent gap to one for a tiny probability.

If d has adjusted exponent below Etiny − 2, a separate strict estimate
decides underflow immediately. Since 2d ≤ 1,

    erf(2d) ≥ (2/√π) (2d − (2d)³/3) > d

by integrating exp(−u²) ≥ 1 − u². Thus 0 < y < 2d and √2 y < 3d,
both strictly inside the first half-step above zero. Restore the sign
before applying the caller's rounding rule.

## Bracket and final rounding

At b seed digits, pass a truncated prefix to the
[guarded inverse](normal.md) in a private context. Drop up to eight
guard digits from the positive estimate and probe on either side of
the discarded cell. A nonpositive, nonfinite or out-of-range estimate
cannot certify anything. Every candidate, even on later retries, needs
two independent checks against the **full exact target**.

For probes L and U, use directed [forward Gaussian enclosures](certified-erf.md)
at w = 2(b+48) places. Require one of the following strict tests.

| Target | Lower probe | Upper probe |
| --- | --- | --- |
| d | upper(erf(L)) < d | lower(erf(U)) > d |
| t | lower(erfc(L)) > t | upper(erfc(U)) < t |

Monotonicity proves L < y < U, independently of the seed's accuracy
and flags. For the normal quantile, multiply by a
[directed square root of two](certified-normal.md). Reverse and negate
the endpoints when the requested result is negative. Round both
endpoints in private copies of the destination context. Require identical
representations and identical flags including inexact. The bracket
must also exclude the rounded value itself. This last check distinguishes
a certified inexact result from an enclosure that rounds uniformly but
could contain an exactly representable root.

## Explicit budgets

The maximum seed width is `Context::MAX_PRECISION / 2 - 48`. The
`_with_limit` variants take the smaller of that width and the caller's
budget. A nontrivial result needs a finite destination precision p within
that seed limit. For a seed of d digits the forward grid needs 2(d+48)
places. Start at p+16 or the seed limit, whichever is smaller, and
double as needed up to the limit. A pass
allows floor(log₂ d) + 16 Newton steps and two forward checks. Integer
products can take three times the grid width plus guards.

An unresolved bracket, precision or flag decision at the limit gives
a quiet NaN with only `INSUFFICIENT_STORAGE` added. The methods make
no guarantee of success for every allowable input. In particular,
close rounding boundaries can require more seed digits and a failed
Newton estimate may leave the required bracket unproved.

## Independent checks

[The generator](../../tools/certified_gaussian_inverse.py) brackets
the inverse by bisection using directed GNU MPFR evaluations of the
forward function. It requires matching libmpdec endpoint representations
and statuses in all ten modes, excluding the rounded value from the
final interval. [The integration tests](../../crates/numkit/tests/certified_gaussian_inverse.rs)
also exercise exact complements of length 10,000, extreme exponent
bounds beyond the default MPFR range, clamped zeros, poles, traps and
a 512-digit reflected pair.

```sh
python3 -B tools/certified_gaussian_inverse.py | cmp - crates/numkit/tests/certified_gaussian_inverse.txt
cargo test --locked -p numkit --features alloc --test certified_gaussian_inverse
```
