# Complete real elliptic integrals

The [Decimal methods](../../crates/numkit/src/math/elliptic.rs) use the
**parameter m**, equal to the square of the modulus k when k is real.
They accept negative parameters too. The integration range is 0 ≤ θ ≤ π/2.

| Method | Integrand | Value at m = 0 | Value at m = 1 |
| --- | --- | --- | --- |
| `Context::elliptic_k(m)` | 1 / √(1 − m sin² θ) | π/2 | +∞ with division by zero |
| `Context::elliptic_e(m)` | √(1 − m sin² θ) | π/2 | 1 |

Values above 1 signal invalid operation. At negative infinity K tends
to zero and E tends to positive infinity. NaNs follow the Context rules.
Exhausted workspace or a failed enclosure returns
quiet NaN with `INSUFFICIENT_STORAGE`.

## Arithmetic-geometric iteration

Start with the lengths 1 and √(1−m) in decreasing order. To avoid
intermediate overflow for large negative parameters divide both lengths
by a common power of ten S, keeping the larger one between 1 and 11.
Let a and b be the resulting lengths. Start the second-kind factor
F at (a²+b²)/2. At step j starting at zero use the current a and b in
all three expressions.

```text
F' = F − 2^j ((a−b)/2)^2
a' = (a+b)/2
b' = sqrt(a b)
```

The two means converge to a common value M. The complete integrals are
K = (π/2) / (S M) and E = (π/2) S F / M with F taken at the limit.
Each update uses directed arithmetic. The next gap (√a − √b)²/2 is at
most half the current gap. Thus the uncomputed correction to F is
positive and bounded by twice the first omitted term. The geometric and
arithmetic means enclose M. The [bounds on π/2](constants.md) come from
Chudnovsky's series.

The implementation forms 1 − m before rounding the parameter. For
0 < m < 1 the integrand gives 0 < E(m) − 1 ≤ √(1 − m). Similarly for
u > 0 the triangle inequality gives 0 < E(−u) − √u ≤ π/2. When these
corrections are sufficiently small, only their sign affects rounding.

Each attempt allows 72 + floor(log₂ p) steps at working precision p,
accounting for the exponent width and quadratic convergence. Working
precision starts 48 digits above the request and doubles when endpoints
disagree on the result or its flags. The large negative shortcut for E
starts with 12 guard digits and rechecks its applicability on retry. There is no formal proof of the
implementation's rounding guarantees.

The [tests](../../crates/numkit/tests/elliptic_integrals.rs) compare all
ten rounding modes with [mpmath references](../../tools/elliptic_integrals.py)
generated at 290 and 370 digits. They also cover Legendre's relation
K(m) E(1−m) + E(m) K(1−m) − K(m) K(1−m) = π/2, extreme negative
parameters and a complement of 10⁻⁵⁰⁰⁰.

## Complete third kind

[`Context::elliptic_pi(n, m)`](../../crates/numkit/src/math/elliptic/third.rs)
integrates 1 / ((1−n sin²θ) √(1−m sin²θ)) over 0 ≤ θ ≤ π/2. The first
argument is the characteristic n and the second the parameter m, in
the same order as the [incomplete integral](elliptic-incomplete.md)
with the amplitude omitted. For example, Π(0.2|0.5) is approximately
2.0929565827318755.

The ordinary real integral requires n < 1 and m < 1. If either argument
exceeds one, the result is invalid. For finite arguments at most one,
equality with one gives positive infinity with division by zero. Negative
infinity gives the limit zero when the other argument is below one and
is invalid at the singular boundary. Zero characteristic reduces to K.

### Duplication and stopping criterion

Set u = a = 1, v = √(1−m), p = √(1−n) and b = 1/p. With t = cot θ,
the integral over the positive real line has integrand

```text
(a t² + b p) / ((t² + p²) √((t² + u²)(t² + v²))).
```

The change of variables s = t − uv/t maps the positive real line onto
the full real line. The factor dt / √((t² + u²)(t² + v²)) becomes
ds / √((s² + (u+v)²)(s² + 4uv)). Pairing s and −s therefore amounts to
adding the rational factors at t and uv/t. Putting these over a common
denominator gives the same integral form with the simultaneous updates

```text
g = uv/p
a′ = a + b/p          b′ = 2(b + ag)          p′ = p + g
u′ = u + v            v′ = 2√(uv).
```

After one step u ≥ v > 0. Substitute t = u cot θ. The remaining radical
in the denominator is √(u² cos²θ + v² sin²θ), between v and u. The
integral of the positive rational factor alone is
R = (π/2)(au+b)/(u+p), by partial fractions. Hence R/u ≤ Π ≤ R/v.
Every update and the final bounds use outward-rounded decimal intervals.
The gap between u and v decides when to form these bounds.

Working precision starts 48 digits above the request and doubles on disagreement. A result requires both endpoints to agree on the rounded
representation and flags, with the rounded value outside the interval.
The step estimate grows with precision as for K and E. An
unrepresentable intermediate, an exact context or unresolved
rounding gives a quiet NaN with `INSUFFICIENT_STORAGE`.

[Tests](../../crates/numkit/tests/elliptic_third.rs) check all ten modes,
near-singular inputs, exponent limits, output precision up to 512 digits
and the identity Π(m|m) = E(m)/(1−m). Generate the independent Acb
brackets with python-flint 0.9.0.

```sh
python3 tools/elliptic_third.py > crates/numkit/tests/elliptic_third.txt
cargo test --locked --features special --test elliptic_third
```

The [extended tests](../../crates/numkit/tests/special_precision.rs)
check both the value and status against strict [Arb and Acb brackets](../../tools/special_precision.py).
Precision growth requires available coefficient storage and a working
context within `Context::MAX_PRECISION`. Refinement has no general
termination guarantee at a rounding boundary.
