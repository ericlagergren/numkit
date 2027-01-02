# Incomplete Legendre elliptic integrals

With `special`, the [three Context methods](../../crates/numkit/src/math/legendre.rs)
accept decimal operands and return a `Decimal`. Each integrates from
0 to amplitude φ in radians. The parameter m is the squared modulus,
and n is the characteristic of the third kind.

| Method | Integrand at θ |
| --- | --- |
| `elliptic_f(phi, m)` | 1/√(1−m sin²θ) |
| `elliptic_e_inc(phi, m)` | √(1−m sin²θ) |
| `elliptic_pi_inc(n, phi, m)` | 1/((1−n sin²θ)√(1−m sin²θ)) |

The supported range is |φ| ≤ 1, |m| ≤ 1 and |n| ≤ 1. The denominators
are strictly positive throughout this range. These functions have
no periodic extension or principal value path. They are odd in φ and
preserve signed zeros. When m and the applicable n are zero, round φ
directly. NaNs propagate and signaling NaNs and infinite inputs raise
`INVALID_OPERATION`.

Unsupported finite arguments, excessive precision and unresolved
evaluations return quiet NaN with `INSUFFICIENT_STORAGE`.

## Coefficients and tail

Let u = sin(|φ|) and q = u². Enclose u by the alternating Taylor series,
including the sign and size of the first omitted term. Since sin(1) is
below 1−1/6+1/120, q < 3/4. Substituting t = sin θ introduces a factor
1/√(1−t²). The resulting integrands are power series in z = t².

Write C(z) = 1/√((1−z)(1−mz)) for the first kind. The second kind
uses (1−mz)C(z) and the third uses C(z)/(1−nz). Denote the coefficients
by Cₖ, Dₖ and Pₖ respectively. All start at one for k = 0. Each integral
at positive amplitude is u times the sum of its coefficients multiplied
by qᵏ/(2k+1).

Differentiating C and matching powers gives the recurrence

```text
2k Cₖ = (2k−1)(1+m) Cₖ₋₁ − (2k−2)m Cₖ₋₂
Dₖ = Cₖ − m Cₖ₋₁
Pₖ = Cₖ + n Pₖ₋₁.
```

For negative m the first two updates add nonnegative terms. At m ≥ 0,
use the equivalent nonnegative recurrences

```text
2k Dₖ = (1−m) Cₖ₋₁ + (2k−2) Dₖ₋₁
Cₖ = m Cₖ₋₁ + Dₖ.
```

Taking absolute values in the convolution for C bounds |Cₖ| by the
coefficient of (1−z)⁻¹, which is one. Thus |Dₖ| ≤ 2 and |Pₖ| ≤ k+1.
After division by 2k+1 every coefficient has magnitude at most one.
From k ≥ 1 onward the normalized tail therefore has magnitude strictly
below 4qᵏ.

## Rounding and limits

For very small amplitudes or parameters, compare the integrand with
one to preserve directed rounding. In the third kind, twice the
logarithmic derivative of the original integrand with respect to
z = sin²θ is 2n/(1−nz) + m/(1−mz). It increases and has the sign
of m + 2n − 3mnz. A sign test at either endpoint can establish the
side of the amplitude even if the cubic correction vanishes.

Start p at 32 digits above the request and double on disagreement.
Allow 2p sine steps and 10p integrated terms per attempt.
Round from inside both strict bounds, after applying odd symmetry.
Require agreement on the representation and flags, an interval
excluding zero and a rounded result outside the open bounds to
establish inexactness. There is no formal proof of the implementation.

The [generator](../../tools/elliptic_incomplete.py) uses python-flint
0.9.0 at 340 digits and requires a zero imaginary part for each Acb
enclosure. The [tests](../../crates/numkit/tests/elliptic_incomplete.rs)
compare both [reference bounds](../../crates/numkit/tests/elliptic_incomplete.txt)
at 34 digits in all ten modes, plus selected 96-digit results, reduction
identities, tiny corrections, traps and work limits.

```sh
python3 -B tools/elliptic_incomplete.py
cargo test --locked -p numkit --features special --test elliptic_incomplete
```

The [extended tests](../../crates/numkit/tests/special_precision.rs)
check both the value and status against strict [Arb and Acb brackets](../../tools/special_precision.py).
Precision growth requires available coefficient storage and a working
context within `Context::MAX_PRECISION`. Refinement has no general
termination guarantee at a rounding boundary.
