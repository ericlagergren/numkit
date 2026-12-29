# Integer-order Bessel functions

With `alloc`, [`Context::bessel_j(n, x)` and `Context::bessel_i(n, x)`](../../crates/numkit/src/math/bessel.rs)
compute the ordinary and modified Bessel functions of the first kind.
Both take a signed 32-bit integer order followed by a real decimal operand.
For example, at x = 1 and n = 0 the ten-digit values are 0.7651976866 and
1.266065878 respectively.

For nonzero finite x both functions support 1 through 512 requested digits.
The power series supports |x| ≤ 928 and |n| ≤ 1,539,948. Above that
argument limit J uses a [Hankel expansion](bessel-wave.md) for |n| ≤ 256
and adjusted exponents through 1,572,864. I retains the power series limit.
Inputs beyond these ranges, unlimited precision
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

## Guard digits and tail size

For r = |x|, the sum of absolute magnitudes is Iₘ(r) ≤ exp(r).
Indeed each term is bounded by r^(2k+m)/(2k+m)! since the binomial
coefficient C(2k+m,k) is at most 2^(2k+m). As exp(r) < 10^(r/2)
for positive r, start with the requested precision plus 48 digits and
ceil(r/2) additional places for possible cancellation. The current
1,024 working digits leave room for r ≤ 2(1,024 − 512 − 48) = 928
even at the maximum request.

The stopping threshold is relative to the leading term of the
normalized series. It does not imply a small absolute error in J.
At working precision p, stop only after checking the upper bound on
the first omitted magnitude against the leading upper bound's adjusted
exponent minus p and checking the decreasing ratio. Add the omitted
tail bound to the directed sum before restoring the power of ten.

To bound the index, k! > (k/3)^k gives

```text
tₖ/t₀ ≤ (r/2)^(2k)/(k!)² < (3r/(2k))^(2k) ≤ 4^(−k)   for k ≥ 3r.
```

For k ≥ 2(p+8) this is below 10^(−p−8). The shared index bound
is max(3·928, 2(1,024+8)) = 2,784. This estimate sets the work
budget. The actual stopping test still uses the directed terms.

Cancellation near a zero of J can erase many digits. Double the
working precision up to 1,024 digits. Require equal rounded endpoints
and equal inexact flags. For the ordinary series also exclude a rounded
value strictly inside the interval, where it could be exact. The tiny
case uses the strict correction sign. A failed tail test or unresolved
rounding returns uncertainty. These finite budgets remain limits under
[#1085](https://github.com/ericlagergren/numkit/issues/1085).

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
cargo test --locked -p numkit --features alloc --test bessel --test bessel_second --test bessel_large
```

## Large orders in the power series

For 0 < |x| ≤ 928 the order bound follows from the index budget.
The largest denominator in the term recurrence is 2784(2784+m).
Requiring that product to fit `u32` gives

```text
m ≤ floor((2³²−1)/2784) − 2784 = 1,539,948.
```

Take the unsigned magnitude before testing the order, including for
the most negative `i32`. This bound applies to the power series only.
The large-argument recurrence still stops at 256, and the indexed
search uses its own order table.

Let a be the adjusted exponent of |x| and u = |x| · 10^(−a), with
1 ≤ u < 10. Keep am outside the computation. Above order 256 evaluate
(u/2)ᵐ by squaring and m! in consecutive blocks of exact `u128`
products. Multiply each block into a running decimal product. For
the lower bound round numerator operations down, denominator products
up and the final division down. Reverse all directions for the upper
bound. Every quantity here is positive.

At p working digits the retained coefficients have at most p digits.
A block has at most 39 digits, so its exact product with the running
coefficient has at most p+39 digits. The exact product in a squaring
or numerator multiplication has at most 2p digits. The leading term
therefore never needs a full factorial coefficient. The upper bound on
order limits each side to fewer than 1,540,000 checked integer products
per attempt and at most 21 bits of exponentiation. Each block except
possibly the last holds at least six factors because 1,540,000⁶ < 2¹²⁸.

There is ample room for the working exponents. The exact numerator lies
between 2^(−m) and 5^m, and m! ≤ m^m < 10^(7m). For the effect of
rounding, let ε = 10^(1−p). Each directed rounding of a positive
normal value gives a factor in [1−ε, 1/(1−ε)]. Unroll the power into
a product tree, counting a reused square twice. At most 2m factors
come from rounding u and u/2, 2m from numerator multiplications,
m from factorial blocks and one from division. Since p ≥ 50,

```text
(1−ε)^(5m+1) ≥ 1 − (5m+1)ε > 1 − 10^(8−p).
```

This also bounds the partial products and their reciprocals, keeping
them far inside the default exponent range. The 48 guard digits cover
this initial loss. The final endpoint check is still required after
series cancellation.

Compute am in `i128`. For |x| < 1 the whole series has magnitude below
2|x|ᵐ ≤ 2 · 10^(am+m). When am+m < etiny−2, use the signed underflow
path before forming the leading term. Otherwise am ≥ etiny−2−m and
am ≤ 2m. These fit in `i64` with room to restore the factored scale.

The [large-order tests](../../crates/numkit/tests/bessel_large.rs)
use [strict Arb brackets](../../crates/numkit/tests/bessel_orders.txt)
at the new endpoints and orders 65,536 through 524,288 at x = 17.
They also check the 512-digit result for J₆₅₅₃₆(928) and two adjacent
80-place inputs where J₂₅₇ straddles half the minimum subnormal.
Regenerate with [python-flint 0.9.0](../../tools/bessel_orders.py).

```sh
python3 -B tools/bessel_orders.py | diff -u crates/numkit/tests/bessel_orders.txt -
cargo test --locked -p numkit --features alloc --test bessel_large large_order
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
sides of ten. The indexed search still stops at 64 even though the
scalar series accepts larger arguments. Only a certified sign at a strictly
interior point moves the bracket. If a proposal rounds to an endpoint,
try its adjacent interior neighbor. Fall back to a rounded midpoint
for a discarded proposal or after 16 iterations.

Use 12 guard digits for the probe coordinates. Grid signs start at
40 digits and refinement signs at 52 digits beyond the request.
Double ambiguous sign precision up to 192 digits, with at most 2,784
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
