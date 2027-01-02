# Sine and cosine integrals

With `special`, call `Context::si` or `Context::ci` on a decimal operand.
Both take arguments in radians and return `Decimal`.

| Method | Definition | At zero | At infinity |
| --- | --- | --- | --- |
| `si(x)` | ∫₀ˣ sin(t)/t dt | Preserves signed zero | ±π/2 at ±∞ |
| `ci(x)` | γ + ln(x) + ∫₀ˣ (cos(t)−1)/t dt | −∞ for either sign, without a flag | +0 at +∞ |

Si is odd. Ci uses the positive real branch. Negative arguments to Ci,
including −∞, return quiet NaN with `INVALID_OPERATION`. NaNs propagate,
with signaling NaNs quieted and `INVALID_OPERATION` raised.

Finite nonzero arguments require |x| ≤ 128. Inexact results, including
Si at infinity, require 1 to 512 significant digits. The
[implementation](../../crates/numkit/src/math/trig_integrals.rs)
returns quiet NaN with `INSUFFICIENT_STORAGE` when a limit is exceeded
or the bounds remain undecided. It has no large-argument asymptotic
expansion or machine-verified rounding proof.

## Series and rounding

For u = |x|, write aₙ = uⁿ/(n n!). Integrate the Taylor series term by
term. The two expansions at positive arguments are

- Si(u) = a₁ − a₃ + a₅ − …
- Ci(u) = γ + ln(u) − a₂ + a₄ − a₆ + …

The [Euler constant and π/2](constants.md) and the
[natural logarithm](certified-log.md) use their existing integer bounds.
For the series use integer arithmetic with scale 10ʷ. Round powers and
terms outwards, exchanging the magnitude endpoints for subtraction.
Take the factor 10ᵏ out of Si, where k is the adjusted decimal exponent
of u. This leaves the first term between one and ten even when cubing
the argument would underflow. If u² is smaller than a working unit,
bound it between zero and one unit without constructing a large divisor.

Advance by aₙ₊₂/aₙ = u² n / ((n+1)(n+2)²). Once u² ≤ (n+1)(n+2),
all subsequent ratios are strictly below one. The remainder then lies
strictly between zero and the first omitted signed term. Stop when
that term is at most two working units in magnitude.

Apply odd symmetry before rounding. At each nonzero bound take the
one-sided rounding limit from inside the open interval. For example,
when Si(x) lies just below a tiny positive x, downward rounding can
still distinguish Si(x) from x. Accept only if the interval excludes
zero and both limits agree on the representation and flags. Require
the rounded result outside the open interval to establish inexactness.
Only these final flags reach the caller.

Start w at the requested precision plus 32 places. Double w as needed
up to 1,024 places, with at most 2,048 terms per attempt. Near a zero
of Ci, cancellation can require many more places than the answer's
significant digits.

## Independent checks

The [generator](../../tools/trig_integrals.py) uses python-flint 0.9.0
at 660 decimal digits to enclose each value with Arb. The
[tests](../../crates/numkit/tests/trig_integrals.rs) round both
[reference bounds](../../crates/numkit/tests/trig_integrals.txt) at
40 digits in all ten modes. Cases include both sides of the first
Ci zero, a point near the second zero, tiny arguments and 512-digit
results at |x| = 128. Other checks cover exponent limits, status,
traps, the logarithmic singularity and unresolved bounds.

```sh
python3 -B tools/trig_integrals.py
cargo test --locked -p numkit --features special --test trig_integrals
```
