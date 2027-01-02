# Real polylogarithms of positive integer order

With `special`, [`Context::polylog(s,x)`](../../crates/numkit/src/math/polylog.rs)
takes the order as a `u32` and a decimal argument. Its result is a
`Decimal`. For |x| < 1, Liₛ(x) sums xᵏ/kˢ over positive integers k.

| Order | Finite arguments | Identities |
| --- | --- | --- |
| 1 | x ≤ 1 | Li₁(x) = −ln(1−x) for x < 1 |
| 2 | x ≤ 1 | `dilog(x)` calls `polylog(2,x)`, with Li₂(1) = π²/6 |
| 3 through `u32::MAX` | x ≤ 1 | Liₛ(1) = ζ(s), Li₃(1) is Apéry's constant |

Both zero signs are preserved. Li₁(1) returns +∞ with
`DIVISION_BY_ZERO`. The limit at −∞ is −∞. Arguments above one cross
the branch cut and signal `INVALID_OPERATION`. NaNs propagate with
signaling NaNs quieted and `INVALID_OPERATION` raised.

Order zero, exact contexts for nontrivial results and unavailable
workspace return quiet NaN with `INSUFFICIENT_STORAGE`.

For x = −exp(t) below −1, write Fₛ(t) = −Liₛ(−exp(t)). Then
Pₛ(t) = Fₛ(t) + (−1)ˢ Fₛ(−t) has derivative Pₛ₋₁(t). Its constant
term is zero for odd positive s and twice the alternating zeta value
for even positive s. Starting with P₀ = 1, integrate the polynomial
and evaluate by Horner's rule. Only the reciprocal argument needs a
series. This costs O(s) polynomial stages.

For very large orders, the positive series tail is at most 3x²/2ˢ
by the integral test. For x = −u < 0, the integral for Fₛ has
integrand u exp(−t) t^(s−1) / ((s−1)! (1+u exp(−t))). Dropping the
last denominator factor gives u and bounds the difference by u²/2ˢ.
Both corrections to x are strictly positive. If the bound is below
both decimal grids, the sign alone decides the rounding direction.

## Real part across the branch cut

`Context::dilog_real(x)` agrees with `dilog` on x ≤ 1 and returns the real
part of Li₂(x) for x > 1. Both infinities give negative infinity. The
interval solver uses reflection for 1 < x < 3/2 and inversion for x ≥ 3/2.

```text
Re Li₂(x) = ζ(2) − ln(x) ln(x−1) − Li₂(1−x)
Re Li₂(x) = 2ζ(2) − ln²(x)/2 − Li₂(1/x)
```

These choices put the series argument within [−1/2, 2/3]. The first
formula computes x−1 before rounding the input to working precision.

## Series bounds

For u = |x| ≤ 3/4, take u outside the sum to retain relative precision
at tiny arguments. Use integer arithmetic in units of 10⁻ᵖ to bound
each u^(k−1) by directed multiplication and each term by division by
the exact kˢ. For positive arguments the tail is strictly between zero
and four times the first omitted term. For negative arguments use
alternation to take the first omitted term's sign and magnitude.

For 0 < u ≤ 1, Euler's transform bounds Aₛ(u) = −Liₛ(−u). After N
steps its approximation multiplied by 2ᴺ is

```text
sum_(k=1..N) (−1)^(k−1) (u^k / k^s) sum_(j=k..N) binomial(N,j).
```

Compute the integer weights by recurrence. The scaled omitted tail is
strictly between zero and one. Indeed, let t have the Gamma(s,1)
distribution. Then Aₛ(u) is the expectation of u/(1+u exp(−t)).
Expanding this fraction as a geometric series in (1−u exp(−t))/2
gives the transform. Since that ratio is strictly between zero and
1/2 almost everywhere, the tail is less than 2⁻ᴺ before scaling.

## Reduction

Use the [logarithm bounds](certified-log.md) and the identities below
to reduce the remaining dilogarithms. Subtract x from one before
rounding x in the reflection near one.

```text
Li₂(x) + Li₂(1−x) = Li₂(1) − ln(x) ln(1−x)     for 0 < x < 1
Li₂(−u) + Li₂(−1/u) = −Li₂(1) − ln²(u)/2      for u > 1
Liₛ(1) = Aₛ(1)/(1−2^(1−s))                   for s ≥ 2
```

For s ≥ 3 and 3/4 < x < 1, use Liₛ(x) = Aₛ(x) + 2^(1−s) Liₛ(x²).
After d steps the residual is positive and below 2 · 2^(−2d), since
ζ(s) < 2. If x rounds upward to one at the working precision, use
0 < Liₛ(1)−Liₛ(x) < 2(1−x), by 1−xᵏ ≤ k(1−x) and ζ(s−1) < 2.

## Limits and verification

Start p at 32 digits above the request and double on disagreement.
A direct series has at most 10p terms and an Euler transform uses
N = 4p terms. Up to 2p duplication steps are allowed per attempt.
Round from inside both strict bounds. Require the same representation
and flags, an interval excluding zero and a rounded value outside the
open interval to establish inexactness. There is no formal proof of
the implementation's rounding guarantees.

The [generator](../../tools/polylog.py) uses python-flint 0.9.0 at
500 decimal digits with Arb's zeta routine at x = 1. The
[tests](../../crates/numkit/tests/polylog.rs) check both
[reference bounds](../../crates/numkit/tests/polylog.txt) in ten modes
at 40 digits plus selected 128-digit results, identities, exponent
limits, traps and exhausted workspaces.

```sh
python3 -B tools/polylog.py
cargo test --locked -p numkit --features special --test polylog
```

The [extended tests](../../crates/numkit/tests/special_precision.rs)
check both the value and status against strict [Arb and Acb brackets](../../tools/special_precision.py).
Precision growth requires available coefficient storage and a working
context within `Context::MAX_PRECISION`. Refinement has no general
termination guarantee at a rounding boundary.
