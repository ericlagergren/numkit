# Integer-order Bessel functions

With `alloc`, [`Context::bessel_j(n, x)` and `Context::bessel_i(n, x)`](../../crates/numkit/src/math/bessel.rs)
compute the ordinary and modified Bessel functions of the first kind.
Both take a signed 32-bit integer order followed by a real decimal operand.
For example, at x = 1 and n = 0 the ten-digit values are 0.7651976866 and
1.266065878 respectively.

For nonzero finite x the supported range is |n| ≤ 256, |x| ≤ 64 and
1 through 512 requested digits. Inputs beyond this range, unlimited precision
and unresolved rounding all return a quiet NaN with `INSUFFICIENT_STORAGE`.
NaNs follow the context propagation rules. The following special cases are
handled before the work limits.

| Input or transformation | J | I |
| --- | --- | --- |
| x = 0 | 1 for n = 0, otherwise 0 | 1 for n = 0, otherwise 0 |
| x = +∞ | +0 | +∞ |
| Negate x | Multiply by (−1)ⁿ | Multiply by (−1)ⁿ |
| Negate n | Multiply by (−1)ⁿ | No change |

The sign conventions apply to zero and infinity too. At infinity J oscillates
with vanishing amplitude. The zero sign here follows parity.

## Power series

Reduce to m = |n| and a nonnegative argument. Start with
t₀ = (|x| / 2)ᵐ / m! and form positive magnitudes
tₖ = tₖ₋₁ x² / (4k(k + m)).
I adds every term. J subtracts the odd-indexed terms.

The implementation factors the decimal exponent of |x|ᵐ out of the sum.
Directed rounding bounds each term and partial sum from below and above.
Once the ratio bound is at most one half, the remaining tail for I is at
most twice the first omitted term. The alternating tail for J has the
first omitted term's sign and at most its magnitude. For exceptionally
small x the correction relative to the leading term is strictly between
zero and x²/2 in magnitude. When this falls below the working grid by at
least eight digits, rounding uses its sign directly.

Both endpoints must agree on the result and inexact flags. Cancellation
near a zero of J can erase many digits. Each retry doubles the working
precision from an initial 48 guard digits up to 1,024 working digits.
The term recurrence stops after at most 1,024 steps per attempt. These
bounds allow unresolved cases and have no formal proof of correct rounding.

The [tests](../../crates/numkit/tests/bessel.rs) compare both functions
in ten rounding modes with [mpmath references](../../tools/bessel.py)
generated independently at 260 and 340 digits. Two consecutive decimal
arguments spaced by 10⁻¹¹⁰ straddle the first positive zero of J₀.
Additional checks cover the order recurrences, signs and exponent limits.
