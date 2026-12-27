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
Calls with finite m < 1 support up to 512 requested digits. Exceeding
the precision or iteration limits or failing to decide rounding returns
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
Machin's formula.

The implementation forms 1 − m before rounding the parameter. For
0 < m < 1 the integrand gives 0 < E(m) − 1 ≤ √(1 − m). Similarly for
u > 0 the triangle inequality gives 0 < E(−u) − √u ≤ π/2. When these
corrections are sufficiently small, only their sign affects rounding.

Each attempt uses up to 96 iterations. The working precision starts 48
digits above the request and doubles up to 2,048 digits when endpoints
disagree on the result or its flags. The large negative shortcut for E
uses directed roots at 12 guard digits and reports an inconclusive result
if their one-sided roundings differ. There is no formal proof of the
implementation's rounding guarantees.

The [tests](../../crates/numkit/tests/elliptic_integrals.rs) compare all
ten rounding modes with [mpmath references](../../tools/elliptic_integrals.py)
generated at 290 and 370 digits. They also cover Legendre's relation
K(m) E(1−m) + E(m) K(1−m) − K(m) K(1−m) = π/2, extreme negative
parameters and a complement of 10⁻⁵⁰⁰⁰.
