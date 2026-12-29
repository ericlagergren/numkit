# Real Airy functions

With `alloc`, [`Context::airy_ai(x)` and `Context::airy_bi(x)`](../../crates/numkit/src/math/airy.rs)
evaluate the standard real solutions of y′′ = xy. At positive infinity Ai
tends to zero and Bi tends to positive infinity. Both oscillate with
vanishing amplitude toward negative infinity. NaNs follow context rules.

The scalar Ai method tries finite arguments of either sign. The Bi
method accepts finite x ≤ 32. Large negative inputs require resolving
the oscillatory phase within the working precision budget.
[`Context::airy_ai_scaled(x)`](../../crates/numkit/src/math/airy/positive.rs)
evaluates exp(2x√x/3) Ai(x) for x ≥ 0. Negative nonzero inputs to
the scaled function signal `INVALID_OPERATION`. Both signed zeros
give Ai(0), and the limit at positive infinity is positive zero.
The [measurement methods](../../crates/numkit/src/real/sets/airy.rs)
retain the interval [−32, 32].

Finite inputs allow up to 512 requested digits. Exceeding these limits
or failing to resolve a sign or rounding within the working budget
returns a quiet NaN with `INSUFFICIENT_STORAGE`.

## Initial data and series

The value and derivative at the origin determine each solution.

| Solution | Value at zero | Derivative at zero |
| --- | --- | --- |
| Ai | 1 / (3²ᐟ³ Γ(2/3)) | −1 / (3¹ᐟ³ Γ(1/3)) |
| Bi | √3 Ai(0) | −√3 Ai′(0) |

The [generator](../../tools/airy.py) uses Arb to bound all four magnitudes
from these gamma formulas. Each [stored value](../../crates/numkit/src/math/airy_constants.txt)
is the lower of two consecutive decimals at 1,040 fractional places. At
any working precision the implementation rounds this lower bound down.
Its next representable neighbor bounds the exact magnitude from above.

Write t₀ = y(0), t₁ = x y′(0), t₂ = 0. Comparing powers in the differential
equation gives tⱼ = x³ tⱼ₋₃ / (j(j−1)) for j ≥ 3. The two nonzero series
therefore advance in steps of three. The algorithm bounds each magnitude
using directed products and divisions, then applies the signs separately.
Once both ratios are at most one half they stay that small. Twice each
first omitted magnitude bounds the corresponding tail. For tiny nonzero x,
the same geometric bound limits the entire displacement from y(0) to 4|x|.

## Positive arguments and scaling

Let ζ = 2x√x/3. For 0 ≤ x ≤ 32, multiply the Ai enclosure by
a directed enclosure of exp(ζ) to get the scaled answer. For x > 32,
compute the scaled function directly and multiply by exp(−ζ) only
for ordinary Ai. This avoids both cancellation between the Taylor
solutions and an exponentially large intermediate in the scaled path.

For x > 0 the [Airy–Bessel relation](https://dlmf.nist.gov/9.6)
gives Ai(x) = √(x/3) K₁⁄₃(ζ)/π. Substitute t = 1+s/ζ in the
[integral for K](https://dlmf.nist.gov/10.32#E8) over t ≥ 1 to obtain

```text
exp(ζ) Ai(x) = F / (2√π x^(1/4))
F = ∫₀^∞ exp(−s) s^(−1/6) (1+s/(2ζ))^(−1/6) ds / Γ(5/6).
```

The positive integral gives 0 < F < 1. For u ≥ 0 the successive
derivatives of (1+u)^(−1/6) alternate in sign, and their magnitudes
decrease with u. Taylor's theorem at zero therefore bounds the
remainder after k terms by the first omitted term with its sign,
even for u > 1. Integrate this finite estimate against the positive
weight. The gamma integral contributes a factor k+5/6 to the ratio
of consecutive magnitudes. Including the Taylor coefficient gives

```text
a₀ = 1
aₖ₊₁ / aₖ = (6k+1)(6k+5) / (48(k+1) x√x).
```

The expansion for F starts 1−a₁+a₂−⋯. Enclose each term outward,
subtracting the upper magnitude at the lower endpoint and conversely.
Use the first omitted term to cover the remainder when its upper
bound falls below 10⁻ᵖ, stops decreasing, or reaches the step budget.
Here p is the working precision. No convergence of the infinite
series is required. Form 1/(x√x) by two divisions and use
√(2τ√x), τ = 2π, for the denominator of the scaled result. This
keeps the scaled path usable when x√x would overflow.

If the asymptotic enclosure cannot resolve rounding, retry with the
Taylor kernel at maximum working precision whenever its geometric
tail test can still succeed. For example at x = 33 the least term
is too large for 160 digits. At x = 96 the scaled expansion supports
the tested 512-digit results. Close rounding boundaries can defeat
both methods.

For x > 32, ζ > x and exp(ζ) Ai(x) < 1. If x ≥ 3(1−Etiny), where
Etiny is the smallest destination quantum exponent, Ai(x) is below
10^(Etiny−1) since exp(3) > 10. Round as a tiny positive result.
When a working lower bound underflows to zero, use strict positivity
in the destination rounding test.

## Negative arguments beyond −32

For x > 32 compute Ai(−x) and Bi(−x) from the same normalized integral
F as on the positive axis. Take principal powers and put ζ = 2x√x/3,
z = x exp(−iπ/3). Then 2z^(3/2)/3 = −iζ and z^(−1/4) =
x^(−1/4) exp(iπ/12).

### Continuation and phase

The positive identity above continues to this ray without rotating
the contour. For a complex argument w with |arg w| < π/3, write
v = 2w^(3/2)/3. The real part of v is positive, so
Re(1+s/(2v)) ≥ 1 for real s ≥ 0. The principal power is analytic
there and its magnitude is at most one. The positive integrable
gamma density dominates the integral locally uniformly. The integral
is holomorphic in the sector, agrees with the Airy identity on the
positive axis, and extends continuously to z by dominated convergence.
Consequently

```text
2√π x^(1/4) Ai(z) = exp(i(ζ+π/12)) S
S = ∫₀^∞ exp(−s) s^(−1/6) (1+i s/(2ζ))^(−1/6) ds / Γ(5/6).
```

Let ω = exp(2πi/3), so z = −ω x. The [Airy connection formulas](https://dlmf.nist.gov/9.2#v)
and conjugate symmetry give

```text
Ai(−x) = −2 Re(ω Ai(z))
Bi(−x) =  2 Re(exp(iπ/6) Ai(z)).
```

These identities can also be checked at zero using the initial
values and derivatives above. Each rotated solution solves the same
differential equation since ω³ = 1. Substitution gives
Re(exp(iθ) S) / √(π√x) with θ = ζ − π/4 for Ai and θ = ζ + π/4
for Bi.

### Finite remainder and directed projection

Expand (1+i u)^(−1/6) about zero to degree k−1 for real u ≥ 0.
The kth derivative has magnitude at most the rising factorial (1/6)ₖ
since |1+i u| ≥ 1. The integral form of the Taylor remainder therefore
bounds its magnitude by (1/6)ₖ uᵏ/k!. Integrating against the
gamma density gives

```text
| S − Σ_(j=0)^(k−1) (−i)^j aⱼ | ≤ aₖ
```

with the same positive coefficients as in the scaled expansion.
Multiplication by exp(iθ) has unit norm, so the projected remainder
is between −aₖ and aₖ. The real weights for consecutive terms are
cos θ, sin θ, −cos θ, −sin θ, repeating in that order.

The [implementation](../../crates/numkit/src/math/airy/negative.rs)
encloses both the phase and normalization using directed bounds on
τ = 2π and √x. For a phase [a,b] round sine and cosine at a with
the certified scalar methods and widen by an upward bound on b−a.
The derivative magnitudes are at most one even across extrema.
A phase wider than seven radians spans a full turn and needs
refinement. If x ≥ 10ᵖ, the spacing at ζ already exceeds a full
turn at p working digits. Skip that grid before forming x√x.

Retry with more working digits when the projection fails to resolve
the result. At the 1,024-digit limit the Taylor solution can still
resolve moderate inputs such as −33 when the omitted term is too
large. Return uncertainty if neither method succeeds. Very large
phases, unresolved zeros and the fixed precision and step budgets
remain limitations under [#1085](https://github.com/ericlagergren/numkit/issues/1085).

## Cancellation and verification

At x = 32, Ai is about 10⁻⁵⁴ while the individual series reach about
10⁵¹. Near a zero, even the sign may be uncertain at first. Each attempt
starts with a fresh enclosure at higher precision. The initial 48 guard
digits are included in the working precision, which doubles up to 1,024
digits. Each attempt allows 2,048 paired steps. Both endpoints must round
to the same representation with the same flags, and the rounded value
must lie strictly outside the interval. There is no formal proof of the
implementation's bounds.

The [tests](../../crates/numkit/tests/airy.rs) compare directly to
[Arb Airy intervals](../../crates/numkit/tests/airy.txt), including
consecutive decimals 10⁻¹¹⁰ apart on opposite sides of each first
negative zero. A separate input within 10⁻¹¹⁰⁰ of the first Ai zero
exercises the precision limit.

The [positive-axis tests](../../crates/numkit/tests/airy_positive.rs)
compare [ordinary and scaled values](../../crates/numkit/tests/airy_positive.txt)
on both sides of 32, through 10⁶ for Ai and 10¹²⁰ for scaled Ai.
The [generator](../../tools/airy_positive.py) checks all 13 inputs
with Arb and the first ten through 96 with MPFR. It also verifies
a [pair of adjacent arguments](../../crates/numkit/tests/airy_scaled_hard.txt)
10⁻¹¹⁰⁰ apart straddling a scaled value of 1/10. The lower argument
exercises unresolved rounding. Additional checks cover signed zero,
directed corrections, extreme exponents and underflow traps.

The [negative-axis tests](../../crates/numkit/tests/airy_negative.rs)
use [strict Arb brackets](../../crates/numkit/tests/airy_negative.txt)
on both sides of −32 and of the 120th negative zero of each function.
The [generator](../../tools/airy_negative.py) checks Ai with MPFR through
−256. The active MPFR 4.2.1 `tai` case uses −256 at 110 binary bits.
The tests compare both functions in all ten modes at the 66 decimal
digits used by the standalone adapter. They also check both functions
at −2²⁶ as an independent stress case, where the upstream test is
disabled. Further checks cover 512-digit answers at −256, reduction
at −10¹²⁰ and unresolved sparse phases.

Regenerate using python-flint 0.9.0, mpmath 1.3.0 and gmpy2 2.3.2 (MPFR 4.2.2).

```sh
python3 -B tools/airy.py
python3 -B tools/airy_positive.py
python3 -B tools/airy_negative.py | diff -u crates/numkit/tests/airy_negative.txt -
cargo test --locked -p numkit --features alloc --test airy --test airy_positive --test airy_negative
```

## Negative zeros

[`Context::airy_ai_zero(k)` and `Context::airy_bi_zero(k)`](../../crates/numkit/src/math/airy/roots.rs)
return negative zeros in descending order. The first is the one closest
to zero. At ten digits with ties to even these first zeros round to
−2.338107410 and −1.173713223 respectively. The index runs from 1
through 38 for Ai and 1 through 39 for Bi. The requested precision
runs from 1 through 34 digits. Index zero signals `INVALID_OPERATION`.
Excess work, unsupported precision and unresolved signs or rounding
give quiet NaN with `INSUFFICIENT_STORAGE`.

### Separation and enumeration

For t = −x the equation becomes y″ + t y = 0. The initial values of
both functions are positive. A zero with zero derivative would force
the solution to vanish identically by uniqueness. All zeros in the
search are simple. Between any two zeros a < b in [0,32], integration
by parts and the Dirichlet Poincaré inequality give

```text
(π/(b−a))² ∫ y² ≤ ∫ (y′)² = ∫ t y² ≤ 32 ∫ y².
```

Thus b−a ≥ π/√32 > 1/2. Scan the 65 points x = 0, −1/2, …, −32.
An unambiguous sign at each end of a cell determines its root count.
Opposite signs imply one zero and equal signs exclude a zero. The full
scan finds 38 zeros of Ai and 39 of Bi. The signs at both ends
of the scan are strict. The next negative zero of either function
lies beyond the scalar series domain. Requests for those later roots
signal `INSUFFICIENT_STORAGE`.

### Signed refinement

Enclose each signed value with the [two directed series](#initial-data-and-series).
Grid signs start at 40 digits. A strict sign requires both bounds to be
positive or both negative. On reaching the kth sign change, put the
negative endpoints in increasing order and refine directly on that
interval. This applies the chosen rounding direction to a negative
root, including when the result overflows.

The [shared search](../../crates/numkit/src/math/zeros.rs) uses the
same [refinement and rounding test](bessel.md#refinement-and-rounding)
as Bessel J zeros. Allow 176 probes, the first 16 with optional
secant proposals. Use 12 guard digits for the coordinates. Refinement
signs start with 52 guard digits, with ambiguous signs retried at
doubled precision up to 192 digits. Every attempt retains the Airy
limit of 2,048 paired series steps. Accept only matching rounded
bracket endpoints with matching inexact flags and a rounded value
outside the open bracket.

The [generator](../../tools/airy_zeros.py) uses python-flint 0.9 to
compare an independent Arb zero enclosure with a half-step sign scan
and direct signs at each stored endpoint. The [77 brackets](../../crates/numkit/tests/airy_zeros.txt)
are each 10⁻⁶⁰ wide. The [tests](../../crates/numkit/tests/airy_zeros.rs)
check every supported index and exercise all ten modes near a midpoint
and a representable grid value.

```sh
python3 -B tools/airy_zeros.py | diff -u crates/numkit/tests/airy_zeros.txt -
cargo test --locked -p numkit --features alloc --test airy_zeros --test bessel_j_zeros
cargo test --locked -p numkit --features alloc --lib full_sign_grid
```
