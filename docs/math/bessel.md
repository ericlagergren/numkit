# Integer-order Bessel functions

With `alloc`, [`Context::bessel_j(n, x)` and `Context::bessel_i(n, x)`](../../crates/numkit/src/math/bessel.rs)
compute the ordinary and modified Bessel functions of the first kind.
Both take a signed 32-bit integer order followed by a real decimal operand.
For example, at x = 1 and n = 0 the ten-digit values are 0.7651976866 and
1.266065878 respectively.

For nonzero finite x the supported range is |n| ≤ 256, |x| ≤ 64 and
1 through 512 requested digits. Inputs beyond this range, unlimited precision
and unresolved rounding all return a quiet NaN with `INSUFFICIENT_STORAGE`.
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

The implementation factors the decimal exponent of |x|ᵐ out of the sum.
Directed rounding bounds each term and partial sum from below and above.
Once the ratio bound is at most one half, the remaining tail for I is at
most twice the first omitted term. The alternating tail for J has the
first omitted term's sign and at most its magnitude. For exceptionally
small x the correction relative to the leading term is strictly between
zero and x²/2 in magnitude. When this falls below the working grid by at
least eight digits, rounding uses its sign directly.

Both endpoints must agree on the result and inexact flags. Cancellation
near a zero of J can erase many digits. Each retry doubles the working
precision from an initial 48 guard digits up to 1,024 working digits.
The term recurrence stops after at most 1,024 steps per attempt. These
bounds allow unresolved cases and have no formal proof of correct rounding.

The [tests](../../crates/numkit/tests/bessel.rs) compare both functions
in ten rounding modes with [mpmath references](../../tools/bessel.py)
generated independently at 260 and 340 digits. Two consecutive decimal
arguments spaced by 10⁻¹¹⁰ straddle the first positive zero of J₀.
Additional checks cover the order recurrences, signs and exponent limits.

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
sides of ten. This scaling does not extend the scalar series beyond
64 or remove cancellation near a root. Only a certified sign at a strictly
interior point moves the bracket. If a proposal rounds to an endpoint,
try its adjacent interior neighbor. Fall back to a rounded midpoint
for a discarded proposal or after 16 iterations.

Use 12 guard digits for the probe coordinates. Grid signs start at
40 digits and refinement signs at 52 digits beyond the request.
Double ambiguous sign precision up to 192 digits, with at most 1,024
series steps per attempt. Use at most 33 grid points and 176 refinement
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
cargo test --locked -p numkit --features alloc --test bessel_j_zeros
cargo test --locked -p numkit --features alloc --lib full_sign_grid
```
