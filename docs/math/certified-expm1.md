# Correct rounding of exp(x) − 1

With `alloc`, [`Context::exp_m1_certified`](../../crates/numkit/src/math/certified_exp/minus_one.rs)
rounds exp(x) − 1 in the caller's mode. For example, rounding 10⁻³⁰
upward after evaluating this function at four digits gives 1.001 × 10⁻³⁰.
Rounding exp(x) to four digits before subtracting one would lose the
small result.

## Inputs and working places

Signed zeros keep their sign and quantum within the destination exponent
limits. Negative infinity gives −1 rounded in the context. Positive
infinity gives infinity. NaNs propagate, with signaling NaNs quieted
and `INVALID_OPERATION` raised.

Every other decimal x is nonzero and algebraic, so exp(x) is transcendental
and subtracting one leaves a transcendental number. Its decimal rounding
must raise `INEXACT` and `ROUNDED`. The method requires finite precision p
and adds working places until the result is certified. An exact context,
or an allocator that refuses the space, gives a quiet NaN and raises only
`INSUFFICIENT_STORAGE`. Existing flags and the caller's trap mask survive.
As for the [natural exponential](certified-exp.md), exact intermediate
products can use twice the working digits plus carry space.

## Subtracting one

The [directed exponential algorithm](certified-exp.md#enclosing-a-finite-result)
provides lower and upper bounds L and U. In copies of the destination
context with cleared flags, compute L − 1 and U − 1, each with the
single rounding of [decimal subtraction](../../crates/numkit/src/decimal/arithmetic.rs).
Only accept identical encodings, including sign and exponent, with
identical conditions including `INEXACT`. All ten modes are monotone,
including `ZeroFiveUp`, which selects one fixed neighbor in each open
gap. An endpoint at one subtracts to an exact zero and cannot certify
the result. Thus accepted bounds have the same sign after subtraction.
On either side of zero, agreement on pre-rounding tininess and overflow
covers the enclosed value. [Underflow and clamping](certified-exp.md#decision-and-conditions)
follow from these conditions and the final encoding.

Start with p + 12 + |a| working places, where a is the adjusted exponent
of x. For small inputs this allows for digits lost in cancellation.
Double the working places on disagreement, always restarting from x.
After the shortcuts below, |a| is at most about p or the number of input
digits, so a tiny exponent alone cannot demand many places.

## Small positive corrections

For a nonzero decimal t, let b be its adjusted exponent, q its stored
exponent and H = 10^(b − p − 1). Suppose 0 < d < min(10^q, H).
We can decide the rounding of t + d using only the open grid cell of
width H containing it.

- A nonzero distance from t to a multiple of H is at least min(10^q, H).
  Thus a point off the grid stays in its cell. A grid point moves into
  the cell immediately above it.
- Near t, the smallest p-digit spacing occurs one decade closer to zero
  at a power of ten. It is at least 10^(b − p) = 10H. Subnormal spacing
  can only increase this minimum. Every representable neighbor, midpoint,
  power of ten and tininess boundary here is a multiple of H.
- Truncate |t| to a multiple of H, then add H/10 to its magnitude.
  For a negative exact grid point subtract H/10 from the magnitude
  instead. Restoring the sign gives an interior point of the required
  cell. It is necessarily inexact at p digits, and rounding it gives the
  same encoding and flags as rounding t + d. The proxy has at most
  p + 3 digits.

For x ≤ −3(p + 1), exp(3) > 10 gives 0 < exp(x) < 10^(−p−1).
Use t = −1 and d = exp(x). This avoids underflow of the intermediate
exponential even at enormous negative arguments. At the other extreme,
x ≥ 10¹⁹ gives overflow in every supported context even after subtracting
one.

For a tiny x use t = x only if 2(a + 1) ≤ min(q, a − p − 1).
This implies |x| < 1/2. Taylor's theorem gives
0 < exp(x) − 1 − x < x² < 10^(2(a + 1)), which proves the required
bound on d. The test against q matters when the input has many digits
and the correction can carry across a rounding boundary.

## Independent checks

The [generator](../../tools/certified_expm1.py) brackets x in binary
and calls MPFR's `expm1` directly in both directions. After outward
decimal conversion, libmpdec must agree on both value and conditions
at the two extremes in every mode. The [tests](../../crates/numkit/tests/certified_exp.rs)
cover adjacent inputs around inverse images of midpoints, tiny corrections
on either side of a power of ten, subnormal and overflow boundaries,
large exponent gaps, repeated traps and exact contexts.

```sh
python3 tools/certified_expm1.py > crates/numkit/tests/certified_expm1.txt
cargo test --locked --features alloc --test certified_exp
```
