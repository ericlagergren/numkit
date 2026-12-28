# Certified shifted logarithms

The [Context methods](../../crates/numkit/src/math/certified_log/plus_one/scaled.rs)
`log2p1_certified` and `log10p1_certified` round log₂(1+x) and log₁₀(1+x)
in the caller's rounding mode. They require `alloc`. The
[guarded operations](stable-logs.md) retain their accuracy contract.

Signed zeros retain sign and quantum within the context's exponent
limits. Positive infinity maps to itself. At −1, the result is −∞ with
division by zero. Smaller arguments signal invalid operation and return
a quiet NaN. NaNs propagate, with signaling NaNs quieted and invalid
operation raised.

## Exact powers

Let b be 2 or 10. For rational log_b(1+x) = m/n in lowest terms, the
power of 2 in (1+x)ⁿ is a multiple of n. The power of 2 in bᵐ is m.
Thus n divides m and the logarithm is integral. Round the exact signed
integer with preferred exponent zero. This preserves flags even when
the destination discards only trailing zeros.

After ignoring coefficient padding, classify nonzero inputs as follows.

- For base ten, 10ᵏ−1 is k nines for k > 0 and 10⁻ᵏ−1 is minus k
  fractional nines. A digit scan recognizes both without exponent
  alignment.
- For base two and x positive, require a normalized integer with last
  digit 1, 3, 5 or 7. Add one and check that there is just one set bit.
- For base two and x negative, a reciprocal power requires x in
  (−1,−0.5] with k fractional digits and final digit 5. Check the
  coefficient identity m = 10ᵏ−5ᵏ directly.

The binary integer test uses at most 4,096 normalized input digits.
A remaining possible binary power outside this limit reports insufficient
storage. The decimal test can scan the entire input. No approximation
is needed to decide a recognized exact case.

## Directed quotients

For other inputs the result is irrational. At w working places let
B = 10ʷ. Obtain integer bounds on B ln(b) and require a strictly
positive lower bound. Normally the [shifted natural logarithm](certified-log.md)
bounds B ln(1+x). If directed addition near −1 cannot establish a
positive lower argument, refine without reporting a pole.

For nonzero |x| < 1/2, integrating t/(1+t) gives

    0 < x − ln(1+x) < x².

Let a = adjusted(x). If a+2 ≤ −w, then x² < 10^(a−w). Bound
B|x|10^(−a) by truncating its normalized coefficient and retaining a
sticky bit. For positive x decrease the lower integer by one. For
negative x increase the upper integer by one. Restore the scale 10ᵃ
to enclose B|ln(1+x)|, retaining relative precision independently of
the distance between x and one.

Given magnitude bounds [L,U] for the numerator and [A,C] for the
denominator, round L/C and U/A in private destination contexts for
positive x. For negative x the bounds are −U/A and −L/C. Apply the
sign before each division, including in a subnormal range. Commit
only if both representations and conditions agree and include inexact.
Since the true answer is irrational, it cannot lie at an exact rounding
boundary. Equal conditions also resolve pre-rounding tininess.

## Very large arguments

For x = bⁿ with adjusted exponent k ≥ p+2, where p is the destination
precision, the result exceeds n by less than 1/(x ln b) < 2·10^(−p−2).
This determines the open rounding cell above n. The binary power check
has the same 4,096-digit limit. For larger unrecognized operands the
directed computation can still decide the result.

For the decimal logarithm suppose k ≥ p+2 and x begins with at least
p+3 nines. Put n = k+1. Then

    1 − 10^(−p−3) ≤ (x+1) / 10ⁿ ≤ 1 + 10^(−n).

On this interval the derivative of log₁₀ is less than one. Its value
therefore differs from zero by less than 10^(−p−3). If the run covers
all n integer digits, x+1 exceeds 10ⁿ unless the exact case already
returned. A shorter run puts it below. Round a strictly interior proxy
on that side of n. This preserves all ten modes even if n itself lies
on a destination midpoint.

## Work limits and independent checks

Special cases and exact classification precede the fractional grid.
The `_with_limit` methods use at most min(max_precision, 100,000) working
places, and the default is 100,000. An irrational answer requires
finite p within budget. Start at p+16 places and double up to the
limit. Exact arithmetic can use twice the grid width plus guards.
If the grid cannot settle both the representation and the flags, return
a quiet NaN and add only `INSUFFICIENT_STORAGE` to the caller's status.

[The generator](../../tools/certified_shifted_logs.py) uses GNU MPFR
4.2 and libmpdec. [The tests](../../crates/numkit/tests/certified_shifted_logs.rs)
include exact integer checks, reciprocal powers, long prefixes, underflow,
traps and nearby inputs on opposite sides of decimal rounding boundaries.

```sh
python3 -B tools/certified_shifted_logs.py | cmp - crates/numkit/tests/certified_shifted_logs.txt
cargo test --locked -p numkit --features alloc --test certified_shifted_logs --test certified_log --test certified_base
```
