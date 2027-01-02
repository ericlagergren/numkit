# Integer-order Bessel functions

With `special`, [`Context::bessel_j(n, x)` and `Context::bessel_i(n, x)`](../../crates/numkit/src/math/bessel.rs)
compute the ordinary and modified Bessel functions of the first kind.
Both take a signed 32-bit integer order followed by a real decimal operand.
For example, at x = 1 and n = 0 the ten-digit values are 0.7651976866 and
1.266065878 respectively.

Both functions accept the full signed 32-bit order range. The argument and
requested precision determine whether to use a convergent series or a
large-argument expansion. Exact contexts and exhausted working storage
return a quiet NaN with `INSUFFICIENT_STORAGE`. The convergent series can
require many terms at large arguments, especially when the argument
is close to a large order of J.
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

For x = u · 10^a with 1 ≤ u < 10, factor 10^(am) out of t₀.
Sum the series with t₀ removed and multiply by an enclosure of (u/2)^m/m!
at the end. For short orders, build the factor by directed products
and divisions. For larger orders, compute

```text
exp(m ln(u/2) − ln Γ(m+1))
```

with directed logarithms, [log-gamma](gamma.md), and exponential bounds.
This uses working precision independent of the factorial's coefficient
length. Taking the unsigned absolute order and widening before adding
one covers both signed 32-bit endpoints.

The normalized absolute series is bounded by both exp(x) and
exp(x²/(4(m+1))). The first bound follows by comparing each term to
x^(2k)/(2k)!, and the second follows from (m+1)···(m+k) ≥ (m+1)^k.
For J, allow half the smaller exponent bound in decimal working digits,
as e^y < 10^(y/2). For I all terms are positive.

Once the ratio bound is at most one half and the first omitted upper magnitude is below the working threshold,
add a directed tail bound. The threshold is relative to the leading
term for J and to the current sum for I. For I it is twice the first omitted upper magnitude. For J
it has the first omitted term's sign and at most that magnitude.
The checked wider term index advances until this test succeeds.
For exceptionally small x, use the strict sign of the relative
correction, whose magnitude is below x²/2.

The power-of-ten scale is computed in `i128`. At x < 1 the result has
magnitude below 2x^m and the reduced function is positive. An upper bound
below the destination's smallest rounding boundary gives signed underflow
directly. For x ≤ m/2, the leading factor is below (3/4)^m by
m! > (m/3)^m, and the normalized absolute sum is below exp(m/16).
Since log(4/3) > 1/4, the result is below exp(−3m/16), giving
signed underflow when m ≥ 16(2−etiny). J is positive up to m by
its differential equation. Otherwise restore the scale after checking
exponent arithmetic.

Require both rounded endpoint representations and flags to agree and
exclude a possible exact result inside the enclosure. Double working
precision if cancellation or proximity to a rounding boundary leaves
the result undecided.

The [tests](../../crates/numkit/tests/bessel.rs) compare both functions
in ten rounding modes with [mpmath references](../../tools/bessel.py)
generated independently at 260 and 340 digits. Two consecutive decimal
arguments spaced by 10⁻¹¹⁰ straddle the first positive zero of J₀.
Additional checks cover the order recurrences, signs and exponent limits.

The [large-argument tests](../../crates/numkit/tests/bessel_large.rs)
compare against [strict Arb brackets](../../crates/numkit/tests/bessel_large.txt)
from [python-flint 0.9.0](../../tools/bessel_large.py). They include J₀
near 255.25 in all modes, both sides of its 81st positive zero,
and 512-digit J₂₅₆ and I₀ at 928. The generator uses mpmath 1.3.0
to select the close arguments and Arb to verify the sign changes.

```sh
python3 -B tools/bessel_large.py | diff -u crates/numkit/tests/bessel_large.txt -
cargo test --locked -p numkit --features special --test bessel --test bessel_second --test bessel_large
```

## Large arguments

J uses [Hankel expansions](bessel-wave.md) when the argument is large
relative to order and precision. I uses the finite integral obtained
from [DLMF 10.32.2](https://dlmf.nist.gov/10.32.E2). With a = m+1/2,
normalize by exp(x)/√(2πx) and substitute t = x(1−s):

```text
F = ∫₀^(2x) exp(−t) t^(a−1) (1−t/(2x))^(m−1/2) dt / Γ(a).
```

This path uses x ≥ max(m²/16, 32(m+p+8)) at p working digits.
Taylor expansion through degree N−1 on t ≤ x gives a remainder
bounded by 2^(N+1) times the first omitted full gamma moment. Indeed
1−t/(2x) ≥ 1/2 bounds the derivative factor of order N.

On t ≥ x replace exp(−t) by exp(−x/2) exp(−t/2) when bounding
the polynomial moments. The kth moment grows by 2^(a+k).
For 1 ≤ k ≤ 2(p+8), the ratio of consecutive full moment magnitudes
is at most m²/(2kx) + k/(2x) < 9. The sum of remote polynomial
magnitudes is consequently below 2^(m+1) · 2 · 18^N exp(−x/2).
For m ≥ 1 the true remote integral is below 2^a exp(−x/2).
For m = 0, integrating the endpoint singularity directly bounds it
by 4√x exp(−x) < exp(−x/2). Together these remote errors are
below 10^(−p−4). Check the local error at each step, and restore
the exponential scale separately from the working arithmetic.

For an early overflow check let k = floor(x/3). When x ≥ 16(m+1),
the arithmetic-geometric mean inequality gives
k! ≤ ((k+1)/2)^k and (m+k)! ≤ ((m+k+1)/2)^(m+k).
Since m+k+1 < 2x/5, one positive term is above
(5/2)^(m+2k) > exp(3x/5−9/5), using log(5/2) > 9/10. Since log(10) < 12/5,
x ≥ 4(Emax+3) also guarantees
overflow with the caller's sign and rounding mode.

The [Arb brackets](../../crates/numkit/tests/bessel_first.txt) cover
both signed order endpoints, arguments around 928, and both
large-argument expansions. Additional
[large-order brackets](../../crates/numkit/tests/bessel_orders.txt)
cover 512-digit J₆₅₅₃₆(928) and adjacent inputs bracketing half the
minimum subnormal. [Z3 checks](../../proofs/bessel_first.py) verify
the algebraic bounds used by the first-kind kernels.

```sh
python3 -B tools/bessel_first.py | diff -u crates/numkit/tests/bessel_first.txt -
python3 -B tools/bessel_orders.py | diff -u crates/numkit/tests/bessel_orders.txt -
cargo test --locked -p numkit --features special --test bessel --test bessel_large
```

## Strictly positive zeros

[`Context::bessel_j_zero(n, k)`](../../crates/numkit/src/math/bessel/zeros.rs)
returns the kth strictly positive zero of Jₙ. For example the first zero
of J₀ rounds to 2.404825558 at ten digits with ties to even. The index
is one-based. Any zero at the origin is excluded. The identity
J₋ₙ = (−1)ⁿ Jₙ gives the same positive zeros at either sign of n.

At 1 through 34 requested digits, the search covers the positive
zeros through x = 64. For each index k the supported absolute orders
run from zero through the entry in the table.

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Maximum order | 56 | 51 | 46 | 42 | 39 | 35 | 32 | 29 | 26 | 24 |
| k | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
| Maximum order | 21 | 19 | 16 | 14 | 11 | 9 | 7 | 5 | 3 | 1 |

Index zero signals `INVALID_OPERATION`. Unsupported sizes or unresolved
work give quiet NaN with `INSUFFICIENT_STORAGE`. A refusal makes no
claim about roots beyond x = 64.

### Counting roots

For m = |n| and 0 < x ≤ 1, the alternating term magnitudes decrease
with successive ratio at most 1/4. Thus Jₘ(x) is strictly positive.

For m > 0 we can skip all cells ending at or before m. Indeed the
leading term (x/2)ᵐ/m! gives Jₘ > 0 and Jₘ′ > 0 just to the right
of zero. Up to a hypothetical first zero at or before m,

```text
(x Jₘ′)′ = (m²/x − x) Jₘ ≥ 0.
```

Thus x Jₘ′ stays positive and Jₘ increases, contradicting that zero.
The scan starts at the last odd integer at or below m, or at one for
order zero. In particular, no order m ≥ 64 contributes a root on
(0,64].

For x ≥ 1 set y(x) = √x Jₘ(x). Bessel's equation gives

```text
y″ + Q(x) y = 0,    Q(x) = 1 − (m²−1/4)/x² ≤ 5/4.
```

A double zero would force y to vanish identically by uniqueness of
the initial value problem. At two zeros a < b, integration by parts
and the Dirichlet Poincaré inequality give

```text
(π/(b−a))² ∫ y² ≤ ∫ (y′)² = ∫ Q y² ≤ (5/4) ∫ y².
```

The integrals are over [a,b]. Hence b−a ≥ π/√(5/4) > 2, including
for J₀. Each cell of the grid 1, 3, …, 63, 64 contains at most one
zero. Require each sampled J interval to lie strictly to one side of
zero. A sign change then identifies a unique zero, and equal signs
exclude a zero. The full sign scan for each m from 0 through 64
checks the table above, including the absence of sign changes for
orders 57 through 64. The last cell [63,64] contains the first
positive root for m = 56. Orders zero and one each have 20 roots
through 64. No order contributes a 21st root in that interval.

### Refinement and rounding

Every sign comes from the directed [power series](#power-series)
before rounding to the caller's context. The factored power of ten is
positive. Use one signed endpoint to suggest secant probes, restoring
that factor for the interpolation. On this grid 1 ≤ x ≤ 64, so
the restored exponent m floor(log₁₀ x) lies in [0,56] for supported
orders. Restoring it matters when successive probes lie on opposite
sides of ten. The indexed search stops at 64. Only a certified sign at a strictly
interior point moves the bracket. If a proposal rounds to an endpoint,
try its adjacent interior neighbor. Fall back to a rounded midpoint
for a discarded proposal or after 16 iterations.

Use 12 guard digits for the probe coordinates. Grid signs start at
40 digits and refinement signs at 52 digits beyond the request.
Double ambiguous sign precision up to 192 digits. Use at most 33 grid points and 176 refinement
probes. Exhaustion, a stalled midpoint or an unresolved sign can fail.

Round both ends of the strict bracket in the caller's mode. Accept only
if the results agree including quantum and flags, signal inexactness and
lie outside the open bracket. This excludes a possible exact result
between the endpoints. Only the selected flags are raised on success.
The implementation has no machine-checked proof.

The [generator](../../tools/bessel_j_zeros.py) uses mpmath 1.3 to locate
each zero and python-flint 0.9 to check both endpoint signs with Arb.
It scans every cell, including those skipped during evaluation, and
stores [506 strict brackets](../../crates/numkit/tests/bessel_j_zeros.txt)
of width 10⁻⁶⁰ for the supported indices. The [tests](../../crates/numkit/tests/bessel_j_zeros.rs)
check each at 34 digits and selected signed orders in all ten modes.

```sh
python3 -B tools/bessel_j_zeros.py | diff -u crates/numkit/tests/bessel_j_zeros.txt -
cargo test --locked -p numkit --features special --test bessel_j_zeros
cargo test --locked -p numkit --features special --lib full_sign_grid
```
