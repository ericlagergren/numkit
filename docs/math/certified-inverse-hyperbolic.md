# Certified decimal inverse hyperbolic functions

With `alloc`, the [inverse hyperbolic methods](../../crates/numkit/src/math/certified_log/asinh.rs)
on `Context` use directed [natural logarithms](certified-log.md) to
round to the destination in all ten modes.

| Method | Real domain | Special results |
| --- | --- | --- |
| `asinh_certified` | All real inputs | Signed zeros and infinities retain their signs |
| `acosh_certified` | x ≥ 1 | +0 at one, +∞ at +∞ |
| `atanh_certified` | −1 < x < 1 | Signed zeros retain their signs, ±1 gives ±∞ and division by zero |

Check the exact domain first. NaNs propagate and other arguments
outside these domains signal invalid operation. Exact zeros pass
through destination rounding, including exponent clamping. The zero
for acosh starts at exponent zero. Special and exact results bypass
the working budget.

## Scaled radicals

Let u = |x| and k = max(0, adjusted exponent of u). Set m = u 10^−k
and v = 10^−k. For nonnegative inputs use

    asinh(u) = k ln(10) + ln(m + √(m² + v²))
    acosh(u) = k ln(10) + ln(m + √(m² − v²)).

With w working places and B = 10^w, keep integer endpoints for Bm.
For k ≤ w, (Bv)² is exactly 10^(2(w−k)). For larger k enclose it in
[0,1]. Square the positive mantissa endpoints and add or subtract
the second interval outwards. In the subtraction case m ≥ 1, so
the lower square is at least B². A zero lower radicand is valid.
Take the integer square root at each end and increment the upper root
if it is inexact. Add the mantissa bounds in the same scale.

The resulting logarithm argument is at least one. This holds for
asinh because either k = 0 and v = 1, or m ≥ 1. It holds for acosh
even when a rounded lower endpoint just touches one. Evaluate the
two logarithm bounds and add k times the corresponding bounds on
ln(10). Keeping k separate avoids exponent overflow even for an
input at the maximum stored exponent with multiple coefficient digits.

## Distance to a pole

For atanh, enclose u by the same mantissa procedure with k = 0.
Evaluate

    atanh(u) = (ln(1 + u) − ln(1 − u)) / 2.

Require a strictly positive lower bound on 1 − u before taking its
logarithm. Refine on failure. Only an exact input of magnitude one
signals division by zero. Subtract opposite logarithm endpoints and
halve with integer floor and ceiling. Restore the input sign for
both odd functions.

## Tiny arguments

For 0 < t < 1/2, the derivative of t − asinh(t) lies between 0 and t².
The derivative of atanh(t) − t is t²/(1−t²) < 4t²/3. Both corrections
are therefore strictly between 0 and u³ for 0 < u < 1/2.

For adjusted exponent h and stored exponent e, take G = 10^(h−p−1)
at destination precision p. Require 3(h+1) ≤ min(e, h−p−1), which
implies u < 1/2. The displacement is now smaller than both G and one
input quantum. An off-grid input stays in its open grid cell because
each nonzero distance to an edge is at least one input quantum. At a
grid point the asinh magnitude falls into the preceding cell and the
atanh magnitude into the following cell. Keep the integer index of
that cell and append a sticky remainder. Even across a power of ten
there is still an explicit guard digit.

## Projection and resource limits

Every finite nonzero answer here is transcendental. For asinh and
acosh, its exponential is algebraic by the radical identity. For
atanh, the exponential of twice the result is rational. The
Hermite–Lindemann theorem excludes a nonzero algebraic answer.
Require agreement on the destination representation and all flags,
including inexactness, at both endpoints. All ten rounding modes
are monotone and tininess before rounding has one threshold.

The `_with_limit(x, w)` variants cap fractional working places.
The default and maximum are 100,000. Finite nonzero answers need
a finite destination precision within the budget. Refine by doubling
up to the limit. On exhaustion return a quiet NaN and add only
`INSUFFICIENT_STORAGE`. Near one the budget may have to reach the
first input digit distinguishing the operand from one. Long tails
can prevent the tiny shortcut when they put an operand near a grid
boundary.

Input storage and exact intermediate products are additional to the
place budget. A refinement can scan the full input to detect a
discarded nonzero tail. The mantissa prefix needs at most w+1 digits
and the squares at most 2w+3 digits. The expense of the logarithm
series follows w even for inputs with enormous positive exponents.

## Independent checks

The [generator](../../tools/certified_inverse_hyperbolic.py) uses MPFR
to bound both input conversion and inverse evaluation. It accepts
a reference only on agreement after libmpdec rounding. The
[tests](../../crates/numkit/tests/certified_inverse_hyperbolic.rs)
also cover the minimum and maximum stored exponents, exact pole
conditions, clamped zeros, long tails and retries near one.

```sh
python3 -B tools/certified_inverse_hyperbolic.py | cmp - crates/numkit/tests/certified_inverse_hyperbolic.txt
cargo test --locked -p numkit --features alloc --test certified_inverse_hyperbolic
```
