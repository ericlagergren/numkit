# Certified Decimal error functions

The [Gaussian methods](../../crates/numkit/src/math/certified_exp/gaussian.rs)
require `apd` and work without `std`. For a finite-precision context they use its rounding mode,
precision, exponent range and clamp setting. A successful result certifies
both the representation and the conditions.

| Method | Function | −∞ | ±0 | +∞ |
| --- | --- | --- | --- | --- |
| `Context::erf_certified` | erf(x) | −1 | input zero | 1 |
| `Context::erfc_certified` | 1 − erf(x) | 2 | 1 | 0 |

Exact special values undergo the usual context rounding and clamping.
Signaling NaNs raise invalid operation. The ordinary decimal methods use these same kernels.

## Refinement and rounding

NaNs, infinities and signed zeros are handled before refinement.
Other inputs require a finite destination precision p. Start with
p+24 working decimal places and double the precision after each
inconclusive attempt while the context and workspace can hold the grid.

Round both endpoints of the final enclosure in private copies of the
destination context. Require identical representations, including the
exponent and sign of zero, and identical conditions including inexact.
Monotonicity fixes the rounded value everywhere between the endpoints.
The exact answer must also lie strictly on one side of that rounded value.
For example, a tight interval around 0.125 can round uniformly to 0.125
at three digits and still fail this last check. The bounds must exclude
0.125 before reporting inexact. This check avoids any irrationality
assumption. For a signed interval, pre-rounding tininess changes at
a single normal threshold, so equal endpoint conditions determine that
flag too. If refinement cannot decide the result and flags, return a
quiet NaN and add only `INSUFFICIENT_STORAGE` to the caller's status.

## Directed factors

Write u = |x|, z = u², B = 10^w and s = min(0, adjusted(u)). Retain
floor and ceiling of B u 10^(−s) and square with outward rescaling to
bound B z. The separate exponent s keeps the relative precision of tiny
erf values. The [integer bounds for π](constants.md) give bounds on B√π
by multiplying by B and taking directed integer square roots. Apply the
[exponential bounds](certified-exp.md) to both endpoints of −z in order
and multiply the resulting coefficients and scales exactly by the
corresponding lower and upper factors. If the square endpoints
coincide, both exponential endpoints come from a single evaluation.

### Central series

Start from the defining integral of erf and set t = u v. Then

    erf(u) = 2u exp(−z) / √π · ∫₀¹ exp(z(1−v²)) dv
           = 2u exp(−z) / √π · Σ tₙ
    t₀ = 1,    tₙ = tₙ₋₁ · 2z/(2n+1).

The integral of (1−v²)ⁿ on [0,1] is 2n/(2n+1) times the previous
integral by integration by parts. This gives the recurrence after
expanding the exponential and integrating the nonnegative terms.

At 1024 or more working places, test whether the two square endpoints
coincide and their common value is at most one with at most 16
decimal places. If so, use [exact binary splitting](erf-binary-splitting.md)
when the exact coefficient estimate fits the three-width scratch
budget plus guards. The split sums a finite rational truncation
exactly. A factorial cutoff bounds the omitted tail by one unit and
the final downward division costs less than one further unit.

For the other central arguments, multiply and divide with integer
floors and ceilings. Once the upper
bound on tₙ is at most one unit on the grid and 4z ≤ 2n+3 is proved,
the omitted sum from n onward lies between zero and twice that upper
bound. Once the ratios are at most one half, the upper term
decreases even after a ceiling until it reaches one grid unit.

### Direct complementary tail

When the lower integer bound on z reaches ceil(w/2), use

    Iₙ = ∫₀^∞ tⁿ exp(−t²−2ut) dt,
    erfc(u) = 2 exp(−z) I₀ / √π.

Integrating the derivative of tⁿ exp(−t²−2ut) gives
1 = 2u I₀ + 2I₁ and n Iₙ₋₁ = 2u Iₙ + 2Iₙ₊₁ for n ≥ 1. Thus

    Rₙ = Iₙ / Iₙ₋₁ = n / (2(u + Rₙ₊₁)),
    erfc(u) = exp(−z) / (√π (u + R₁)).

Every ratio is positive. At depth d, start with 0 ≤ R_d ≤ d/(2u).
Working backwards, divide by the upper denominator for the lower bound
and by the lower denominator for the upper bound. Both divisions share
the exact scaled numerator k·10^(2w)/2 at level k. The
[depth estimate](../../crates/numkit/src/math/gaussian.rs) accumulates
the reciprocal of the relative width to choose the depth from w and
the square. Every positive depth yields an enclosure. The direct expression preserves the tail even
when rounding erf would give exactly one.

In either regime recover the requested value using odd symmetry of
erf and erfc(−u) = 2 − erfc(u). Direct each addition and subtraction
outwards. Keep the sign through final rounding.

## Open intervals and costs

For u > 0, the integral gives 0 < erf(u) < 2u. If adjusted(u) < −p−2,
erfc(x) lies strictly inside half the neighboring spacing on its
known side of one. The positive ratio R₁ also proves

    0 < erfc(u) < exp(−z) / (u√π).

When z ≥ 3(p+2), the omitted tail in ±erf(u) or erfc(−u) is strictly
between zero and 10^(−p−2), since exp(3) > 10. Project a small nonzero
displacement on the same side of the limiting integer. It shares the
rounded result, pre-rounding tininess and inexactness in all ten modes.
For u ≥ 2·10⁹ the same inequality puts the direct positive tail strictly
inside the first half-step above zero even at the smallest possible
Etiny, since 4·10¹⁸ / 3 exceeds 10¹⁸ + `Context::MAX_PRECISION`. No giant power of ten
is constructed.

Each working grid uses O(w) series terms or continued fraction levels.
Exact integer intermediates can use three times the working width plus
guards. A long input can require scanning its discarded digits on every
retry. Each grid needs a valid working context and a coefficient
workspace. Cases arbitrarily close to a rounding boundary can require
arbitrarily many working places and there is no elapsed-time bound.

## Independent checks

[The reference generator](../../tools/certified_erf.py) uses directed
GNU MPFR evaluations on both endpoints of each input enclosure and
libmpdec for final decimal rounding. [The tests](../../crates/numkit/tests/certified_erf.rs)
cover all rounding modes near normal and subnormal boundaries, inputs
on either side of the series switch, long coefficients, ambiguous
inexact flags and extreme exponential ranges.

```sh
python3 -B tools/certified_erf.py | cmp - crates/numkit/tests/certified_erf.txt
python3 -B tools/certified_gaussian_precision.py | cmp - crates/numkit/tests/certified_gaussian_precision.txt
cargo test --locked -p numkit --no-default-features --features apd --test certified_erf
```

The high-precision witnesses cover the five forward functions at 4097
digits, the three inverses at 513 digits, and adjacent inverse targets
that require refinement past 512 seed digits at a three-digit destination.
The reproducible timing test reports the median nanoseconds per call of
five runs per case. Run it in release mode on each native architecture.

```sh
cargo test --locked -p numkit --no-default-features --features apd --release --test certified_gaussian_bench -- --ignored --nocapture
```
