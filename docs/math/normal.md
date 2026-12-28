# Standard normal probabilities and inverse error functions

With `alloc`, [these Context methods](../../crates/numkit/src/math/gaussian/normal.rs)
accept a decimal operand and use the caller's rounding mode. Each returns
a `Decimal`. For certified rounding, see [standard normal probabilities
and density](certified-normal.md), [forward error functions](certified-erf.md)
and [inverse Gaussian functions](certified-gaussian-inverse.md).

| Method | Domain | Left endpoint | Center | Right endpoint |
| --- | --- | --- | --- | --- |
| `normal_cdf(x)` | [−∞, +∞] | 0 | Φ(±0) = 1/2 | 1 |
| `normal_sf(x)` | [−∞, +∞] | 1 | P(Z > ±0) = 1/2 | 0 |
| `normal_pdf(x)` | [−∞, +∞] | 0 | φ(±0) = 1/√(2π) | 0 |
| `normal_inv(p)` | [0, 1] | −∞ | Φ⁻¹(1/2) = 0 | +∞ |
| `erf_inv(x)` | [−1, 1] | −∞ | ±0 retains its sign | +∞ |
| `erfc_inv(x)` | [0, 2] | +∞ | erfc⁻¹(1) = 0 | −∞ |

Infinite inverse results at domain endpoints signal `DIVISION_BY_ZERO`.
Arguments outside a domain signal `INVALID_OPERATION` and return a quiet
NaN. NaNs propagate, with signaling NaNs quieted and invalid operation
raised. These rules and the exact center values apply before the precision
limit. Exact finite results undergo normal context rounding and clamping.
The density at either sign of zero is inexact, so the precision limit
applies there too.

## Accuracy and cost

The other cases use guarded approximations with `INEXACT` and `ROUNDED`.
The final rounding determines range flags. There is no universal guarantee
of correct rounding near a boundary. A requested precision p above 1,024,
an exact context for a nontrivial result, failed input normalization or
failure to converge within 32 Newton steps returns a quiet NaN and raises
`INSUFFICIENT_STORAGE`.

The fixed-point workspace carries 2(p+48) decimal places plus binary
guard bits. The extra places accommodate cancellation in the alternating
series and when recovering the complement. Each Newton step uses a
series or continued fraction with depth growing at most linearly with p,
plus elementary operations on working integers. Exact input arithmetic
can also require space proportional to the supplied coefficient length.

## Forward evaluation

Use `normal_sf(x)` for the probability that a standard normal variable
exceeds x. At 16 significant digits, for example, `normal_cdf(20)`
rounds to one while `normal_sf(20)` gives 2.753624118606234 × 10⁻⁸⁹.
The two functions share a kernel that evaluates the upper probability
as Φ(−x). Reflection takes place after handling NaNs.

For y = |x|/√2, Φ(−|x|) = erfc(y)/2 and Φ(|x|) = 1 − erfc(y)/2.
With z = y² below p+48, use the existing
[Gaussian series](../../crates/numkit/src/math/gaussian.rs) for erf(y)/y.
For larger z, keep the exponent of the positive tail separate. Its
continued fraction gives D in

    erfc(y) = exp(−y²) / (√π D)
    D = y + (1/2)/(y + 1/(y + (3/2)/(y + …))).

Thus the small lower probability never comes from subtracting a rounded
CDF from one. At |x| ≥ 10¹⁰ the lower tail is below every destination
quantum because erfc(y) ≤ exp(−y²). For positive x the same bound permits
a one-sided correction to one when z exceeds 3(p+8). For |x| less than
10^(−p−6), the density is less than one, so a correction on the appropriate
side of 1/2 gives the desired direction even for very small x.

For the density φ(x) = exp(−x²/2)/√(2π), evaluate the exponential
with a separate decimal exponent. Divide the coefficient by √(2π)
at the working precision, then restore the exponent before the final
context rounding. This preserves tiny densities even when they are
below the smallest fraction in the working binary scale. As for the
small tail, |x| ≥ 10¹⁰ puts the density below every destination quantum.

## Inversion

Use Φ⁻¹(p) = −√2 erfc⁻¹(2p), reflection about one for erfc⁻¹ and odd
symmetry for erf⁻¹. Exact decimal subtraction preserves small distances
from the center and the finite domain boundaries. Solve for y ≥ 0 using
the smaller of a center distance d and its complement t.

- In the center solve erf(y) = d, starting at √π d/2. Multiply the
  residual by √π exp(y²)/2 for the Newton step. For d below 10^(−p−48)
  retain only the linear term and scale the original decimal coefficient
  directly. The relative correction is O(d²), below the working precision
  at that cutoff. For larger inputs the cubic term can affect rounding
  at a normal or subnormal boundary.
- In the tail solve H(y) = −ln(t), where H(y) = −ln(erfc(y)). The estimate
  √(−ln(t)) is an upper bound. For large y use the same denominator D as
  the CDF. Then H(y) = y² + ln(√π D) and H′(y) = 2D. This cancels the
  exponential analytically and permits probabilities with enormous
  negative exponents. At smaller y the series gives erfc(y) and
  H′(y) = 2 exp(−y²)/(√π erfc(y)).

Stop when the absolute Newton step falls below 10^(−p−18) in the tail
or 10^(−p−18+adjusted(d)) in the center. Restore the sign and, for a
normal quantile, the √2 scale before rounding.

## Independent checks

[The generator](../../tools/normal.py) evaluates each case in mpmath at
300 and 400 decimal digits and requires agreement to 150 significant
digits. For very small probabilities it uses the secant method on
mpmath's log of erfc. Python libmpdec rounds the references in all ten
modes. [The tests](../../crates/numkit/tests/normal.rs) also cover signed
zero, endpoints, traps, work limits, tiny tails and round trips.

The [Arb generator](../../tools/normal_tails.py) uses python-flint 0.9.0
to place each survival probability and density strictly between
[adjacent decimal endpoints](../../crates/numkit/tests/normal_tails.txt)
at 125 significant digits. Tests require the rounded endpoints and flags
to agree for all ten modes at 1, 5, 16, 34 and 100 digits, including tight
exponent limits and inputs on both sides of the series cutoff.

Regenerate on GNU/Linux with mpmath 1.3 and `libmpfr.so.6` installed.
The shared rounding harness imports the MPFR library.

```sh
python3 -B tools/normal.py > crates/numkit/tests/normal.txt
python3 -B tools/normal_tails.py > crates/numkit/tests/normal_tails.txt
cargo test --locked --features alloc --test normal --test gaussian
```
