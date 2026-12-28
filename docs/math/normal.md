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

## Allocation-free standard normal functions

The ten BID and DPD formats provide the const methods
`normal_cdf_round(mode)`, `normal_sf_round(mode)` and
`normal_pdf_round(mode)`. They return the value and its status.
Generic code can use `DecimalGaussianRound`. The matching methods on
`InterchangeContext` omit the `_round` suffix and record the status.
The endpoint and signed-zero rules in the table above apply.

The [word kernel](../../crates/numkit/src/interchange/transcendental/normal.rs)
uses unsigned 1024-bit arithmetic with directed bounds at 128 decimal
places. Write a = |x|. Enclose 1/√(2π) with integer square root and
division. Evaluate exp(a²/2) by the
[bounded exponential](../../crates/numkit/src/interchange/transcendental.rs)
and divide by its mantissa, keeping the inverse power of ten separate.
This gives the density φ(a) without losing the small tail to the fixed
workspace scale.

### Center and tails

For a < 8 use the series

    Φ(a) − 1/2 = a φ(a) Σ (a²)^k / (2k+1)!!   for k ≥ 0.

Differentiating the right hand side cancels every term except φ(a),
and it vanishes at zero. After term 64 each ratio is below 1/2.
One more copy of the last upper term covers all omissions. Stop when
that bound is below 1,024 workspace units or after term 320. The sum
is at most exp(32) since (2k+1)!! ≥ 2^k k!. Even accounting for upward
rounding, each step adds at most two units before propagation, and
any subsequent product of ratios is at most exp(32). Thus the sum
stays below 10^15, and products before rescaling fit in 1024 bits.

For a ≥ 8 define

    J_k = ∫₀^∞ t^k exp(−at − t²/2) dt.

A change of variables gives Φ(−a) = φ(a) J₀. Integration by parts
gives 1 = a J₀ + J₁ and k J_{k−1} = a J_k + J_{k+1} for k ≥ 1.
Hence D_k = a + J_{k+1}/J_k lies between a and a + (k+1)/a.
Start there and propagate D_{k−1} = a + k/D_k with reversed endpoints
until J₀ = 1/D₀. Use 512 levels below 16, 256 below 32 and 128
thereafter. Each starting interval is valid independently of depth.
The largest numerator is 513 × 10^256, within the same integer width.

### Rounding and limits

For |x| < 10^(−p), either probability differs from
1/2 by less than half a unit in the last place because φ(t) < 1/2.
Use the strict sign of x to round that displacement. At a ≥ 20 the
smaller probability is strictly between zero and φ(a)/a < 10^−88.
Round the larger one from just below one, and still evaluate the small
one directly. At a ≥ 3000 even the density is below half the least
decimal256 subnormal. A positive value in that same rounding interval
gives all underflow and clamping flags. Otherwise a²/2 < 4,500,000
is within the bounded exponential's range.

For the other finite cases, require that rounding both bounds down
gives the same word and that rounding the lower bound down is inexact.
The enclosure then excludes every representable value. Require agreement
in the requested mode and on range conditions too. If either check
fails, return a quiet NaN with `INSUFFICIENT_STORAGE`.

The [word tests](../../crates/numkit/tests/word_normal.rs) compare
[directed MPFR references](../../crates/numkit/tests/word_normal.txt)
in every rounding mode. The [generator](../../tools/word_normal.py)
uses erfc on the appropriate side of x/√2, and directed π, square
root and exponential for densities. Both outward endpoints must agree
under libmpdec, including flags.

```sh
python3 -B tools/word_normal.py > crates/numkit/tests/word_normal.txt
cargo test --locked -p numkit --no-default-features --test word_normal
```

### Error functions on interchange words

`DecimalGaussianRound` also provides `erf_round` and `erfc_round`.
The inherent methods are const. `InterchangeContext::erf` and
`InterchangeContext::erfc` record the result flags. These directed APIs
share the normal bounds above. The existing guarded methods on
`DecimalSpecial` keep their original behavior.

Both operations propagate NaNs before reflection. At either zero,
`erf_round` preserves the input sign and exponent and `erfc_round`
returns one. At ±∞, erf returns ±1. At −∞ and +∞, erfc returns two and
zero respectively. These finite limits are exact.

For a = √2 |x|, the positive error function equals 2Φ(a) − 1 and its
complement equals 2Φ(−a). Bound √2 by integer square root, including the
input uncertainty in the series, density and continued fraction.
Use the center series only if the upper endpoint of a is at most 8.
Otherwise the fraction is valid for the whole interval because its
lower endpoint is positive.

- In the center, retain the linear factor of a separately, scaling
  |x| to a significand in [1, 10) for inputs below one. Restore the
  original decade on the interval for erf before destination rounding.
  This preserves the leading term even at the least subnormal.
- For |x| < 10^(−p−1), 0 < erf(|x|) < 2|x| for nonzero x. Its magnitude
  is below half either spacing at one, so round erfc on the side given
  by the input sign. Otherwise use the full interval for the displacement.
- In the tail, return the positive erfc enclosure directly. Recover
  |erf(x)| and erfc(−|x|) from that interval by subtraction from one
  or two. At |x| ≥ 15 the displacement is strictly between zero and
  exp(−225), below half the smaller spacing for every word format.
  At |x| ≥ 2200 even the positive erfc tail lies below half the least
  decimal256 subnormal. The remaining arguments to the exponential
  are bounded by 4,840,000 plus outward rounding error.

The [tests](../../crates/numkit/tests/word_normal.rs) use independent
[MPFR bounds](../../crates/numkit/tests/word_erf.txt) in both signs,
including the immediate neighbors of √32 and the boundaries of
subnormal outputs. The [generator](../../tools/word_erf.py) reverses
the input direction for the decreasing complementary function.

```sh
python3 -B tools/word_erf.py > crates/numkit/tests/word_erf.txt
cargo test --locked -p numkit --no-default-features --test word_normal
```

### Gaussian inverses on interchange words

The const methods `normal_inv_round`, `erf_inv_round` and
`erfc_inv_round` share the `DecimalGaussianRound` trait and each has
a corresponding method on `InterchangeContext`. The domain and poles
match the table above. At zero the inverse error function preserves the
input sign and exponent. The other two functions give +0 at their centers.

The [inverse kernel](../../crates/numkit/src/interchange/transcendental/normal/inverse.rs)
uses the positive normal coordinate a. Its value is the magnitude of
the normal quantile or √2 times the magnitude of an inverse error
function. Restore sign and scale only after verifying a bracket.

For an interior argument away from the center, reduce the problem to
a positive center distance d or positive tail probability t, each at
most 1/2. For inverse erf use |x| for d and 1 − |x| for t. For inverse
erfc first reflect x around 1 to obtain t = min(x, 2 − x), and set
d = 1 − t. For the normal quantile use the same reflection on 2x.
Only the smaller distance is needed. Inputs below 0.1 in magnitude
can keep their full significand and separate exponent. All subtractions
for the other inputs are exact at the 128-place working scale because
their fractional parts occupy at most 70 places.

The two equations are strictly increasing on the search domain.

- At the center write d = m × 10^e with 1 ≤ m < 10. Solve
  (2Φ(a) − 1) / 10^e = m for z = a / 10^e. Carry the scale separately
  through the positive series to preserve even the smallest subnormals.
  The derivative with respect to z is 2φ(a). The initial estimate is
  m / (2φ(0)).
- In the tail solve −ln(2Φ(−a)) = −ln(t) for z = a. Start from
  √(−2 ln(t)). The inverse derivative is Φ(−a) / φ(a), available directly
  from the continued fraction. Near the center use the series to compute
  this ratio. For the log of the small tail, retain the separate decade
  from the density and normalize the mantissa before applying the
  [directed logarithm](../../crates/numkit/src/interchange/transcendental.rs).

Take at most 12 Newton steps. Each evaluation first requires z in
[1/4, 16] for the scaled center or [1/4, 3000] for the tail. Thus a
is at most 1.6 or 3000 respectively. Normalize the tail mantissa only
if it is at least 10^−20, limiting the adjustment to 20 decades. The
logarithm requires a positive normalized interval within [1, 100].
The small argument of a center calculation never needs an expansion
proportional to its exponent.

A step below 10^−96 is a reason to try verification. Evaluate two
fresh forward intervals at z ± 10^−90 and require the left interval
to lie strictly below the target interval and the right strictly above.
This proves containment independently of the starting estimate and
the Newton steps. Divide the resulting bracket by √2 when appropriate,
restore the sign and any separate center scale, and apply the same
strict inexactness and rounding checks as for the forward functions.
A failed guard, bracket or rounding test gives a quiet NaN with
`INSUFFICIENT_STORAGE`.

The [reference generator](../../tools/word_gaussian_inverse.py) uses
mpmath 1.3 to propose decimal brackets. GNU MPFR independently verifies
strict forward inequalities at 2048 bits. libmpdec must agree on the
[results and flags](../../crates/numkit/tests/word_gaussian_inverse.txt)
at both endpoints in all ten modes.

```sh
python3 -B tools/word_gaussian_inverse.py > crates/numkit/tests/word_gaussian_inverse.txt
cargo test --locked -p numkit --no-default-features --test word_normal
```
