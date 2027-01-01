# Large positive arguments for ordinary Bessel functions

The [scalar expansion](../../crates/numkit/src/math/neumann/wave.rs)
applies when x is large relative to order and working precision for
[J](bessel.md), or when x exceeds twice the working precision for
[Y](bessel-second.md). It also supplies both components of
[Hankel functions](hankel.md) above 928. Both can switch to their convergent
series when the Hankel remainder is too wide. The indexed zero
search and measured functions retain their separate domains.

## Continuation and normalization

For n equal to zero or one set α = n−1/2. Substitute t = z(s−1) in
the integral over s from 1 to ∞ in
[DLMF 10.32.8](https://dlmf.nist.gov/10.32.E8), first for positive
real z. This gives

```text
Kₙ(z) = √(π/(2z)) exp(−z) Fₙ(z),
Fₙ(z) = ∫₀^∞ exp(−t) t^α (1+t/(2z))^α dt / Γ(α+1).
```

Use principal powers. For Re z ≥ 0, |z| ≥ δ > 0 the quantity
1+t/(2z) has real part at least one. The absolute integrand is
bounded by exp(−t) t^α (1+t/(2δ))^(1/2), integrable for both orders.
The integral is holomorphic on the open right half-plane and continuous
up to each nonzero boundary point by dominated convergence. The identity
theorem gives the formula throughout that half-plane. Take the limit
at z = −ix for x > 0, away from the cut of K.

By [DLMF 10.27.8](https://dlmf.nist.gov/10.27.E8),
Hₙ⁽¹⁾(x) = (2/π)(−i)^(n+1) Kₙ(−ix). The inverse square root of −i
contributes exp(iπ/4). Combining factors gives

```text
Hₙ⁽¹⁾(x) = (−i)^n W Fₙ(−ix) / √(πx),
W = cos x + sin x + i(sin x − cos x).
```

Take the real part for J and the real part after a further multiplication
by −i for Y. Rotating by successive powers of −i selects the real part,
the imaginary part, the negative real part and the negative imaginary part.

## Taylor remainder on the imaginary axis

For v = t/(2x) ≥ 0 expand (1+iv)^α in v through degree N−1, N ≥ 1.
On 0 ≤ s ≤ v its Nth derivative has magnitude

```text
|α(α−1)…(α−N+1)| · |1+is|^(α−N) ≤ |α(α−1)…(α−N+1)|.
```

This includes n = 1, N = 1 since then α−N = −1/2. Taylor's integral
remainder has norm at most |binom(α,N)| v^N. Integrating the finite
polynomial and this bound against the positive gamma density gives
a remainder for Fₙ bounded by the magnitude of term N, where

```text
a₀ = 1,
aₖ = binom(α,k) (i/(2x))^k Γ(α+k+1)/Γ(α+1),
aₖ/aₖ₋₁ = i(4n²−(2k−1)²)/(8kx).
```

For n = 1 the first multiplier is +3i/(8x). All other multipliers for
orders zero and one are negative imaginary. The bound holds for every
finite truncation, including past the least term. Stop before a term
whose upper magnitude reaches the previous upper magnitude, drops below
10^(−p) at p working digits or reaches the index limit. The index limit
is 2(p+8) for both J and Y. Since |W| = √2,
add an absolute error of twice the first omitted upper magnitude on
both sides of the projected sum. This gives strict bounds even if the
asymptotic series alone cannot yield all requested digits.

For J, the same integral and term formula also hold at higher orders.
If N ≥ n, the same omitted-term bound applies. Otherwise
log(1+s²) ≤ s for s ≥ 0, so the magnitude of the derivative factor
is bounded by exp((α−N)t/(4x)). The remaining gamma integral gives
a multiplier (1−q)^(−n−1/2−N), with q = (α−N)/(4x).
When x ≥ max(n²/16, 8(n+1)), q < 1/2 and
−log(1−q) ≤ 2q. The multiplier is at most e^8 since
(n+1/2+N)(α−N) ≤ n². After projection the implementation uses
20,000 times the first omitted upper magnitude for this case.

## Phase, recurrence and rounding

Evaluate [certified sine and cosine](certified-trig.md) in both
directions on the original decimal input. Phase reduction must fit the available trigonometric working precision
and storage. Rounding x before this reduction could
change the phase by many periods. Only the amplitude and term ratios use the
working enclosure of x.

Use directed interval arithmetic for every term and projection. The
order-zero and order-one expansions can also be propagated through the
recurrence Bⱼ₊₁ = (2j/x) Bⱼ − Bⱼ₋₁. The common scale 1/√(πx)
can be applied after this linear recurrence. Use the [Chudnovsky bounds](constants.md)
for π at p+8 places, directed multiplication and square root, and divide
outward. Restore signs before rounding, including the odd-order J
reflections for either negative x or negative order.

Start p at the request plus 48. Require a strict enclosure excluding
zero. Round just inside both endpoints, checking that representation
and flags agree, the result is inexact and lies outside the open
enclosure. Double p on an unresolved rounding. J and Y switch to their
convergent series when x ≤ 2p, adding ceil(x/2) places for
cancellation. This lets refinement continue when the smallest omitted
Hankel term cannot give a tight enough enclosure. An unsupported phase,
arithmetic failure or exhausted working precision or storage gives
`INSUFFICIENT_STORAGE`.

## Independent checks

The [tests](../../crates/numkit/tests/bessel_large.rs) use
[Arb](../../tools/bessel_large.py) at 1,400 digits for J₀(70000)
in all modes at 48 digits, sign reflections and both sides of the
transitions at orders 256 and 64. Neighboring 80-place inputs around
zeros check cancellation. Closer inputs at 550 and 400 places exercise
the deeper J and Y refinements.

For 2^262143 and 3 · 2^262141, the [phase generator](../../tools/bessel_phase.py)
uses gmpy2 2.3.2 and GNU MPFR 4.2.2 to bound J₀, J₁, Y₀ and Y₁ between
[decimal grid points](../../crates/numkit/tests/bessel_phase.txt).
It checks both 320-bit directed results as exact rational numbers.

```sh
python3 -B tools/bessel_large.py | diff -u crates/numkit/tests/bessel_large.txt -
python3 -B tools/bessel_phase.py | diff -u crates/numkit/tests/bessel_phase.txt -
cargo test --locked -p numkit --features special --test bessel_large
```
