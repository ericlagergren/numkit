# Jacobi elliptic functions

With `special`, the [three Context methods](../../crates/numkit/src/math/jacobi.rs)
accept a real argument u and parameter m, the **squared modulus**. For the
continuous increasing amplitude φ defined by the elliptic integral
F(φ|m) = u with φ(0) = 0, the results are

| Function | Value | m = 0 | m = 1 |
| --- | --- | --- | --- |
| `jacobi_sn(u, m)` | sin φ | sin u | tanh u |
| `jacobi_cn(u, m)` | cos φ | cos u | 1/cosh u |
| `jacobi_dn(u, m)` | dφ/du = √(1−m sin²φ) | 1 | 1/cosh u |

The inputs are finite u and 0 ≤ m ≤ 1. At u = ±0,
sn preserves the signed zero and cn and dn give one. Also dn is
exactly one when m = 0. These special cases use ordinary context
rounding. NaNs propagate. Infinite operands and signaling NaNs
raise `INVALID_OPERATION`.

Finite inputs outside the supported range, excessive precision and
unresolved evaluations return quiet NaN with `INSUFFICIENT_STORAGE`.

## Period reduction

For |u| ≤ 8, use r = |u| directly. This costs at most three extra
doublings and avoids computing a period. For larger arguments and
m < 1, enclose the [quarter period K](elliptic-integrals.md) in
both rounding directions. The integrand defining F is π-periodic,
so F(φ+π|m) = F(φ|m) + 2K. For **any** integer n, put

```text
r = |u| − 2nK
sn(abs(u)|m) = (−1)^n sn(r|m)
cn(abs(u)|m) = (−1)^n cn(r|m)
dn(abs(u)|m) = dn(r|m).
```

Round an estimate of |u|/(2K) to an integer at exponent zero and
read parity from its last digit. Either choice near a half-integer
is valid. Enclose the subtraction with directed interval arithmetic
and evaluate at |r|, reflecting sn for negative r. If n exceeds
the working digit budget, the residual includes zero or a denominator
cannot be separated from zero, refine from the original operands.
Very large period counts, severe cancellation and m close to one
can exhaust the budget. There is no fixed maximum number of periods.

For |u| > 8 at m = 1, there is no finite period. Use certified tanh
for sn and reciprocal bounds from directed certified cosh for cn
and dn. The reciprocal path requires representable cosh bounds.

## Initial enclosure

Reduce |r| to at most one with h halvings, then halve another
p times at working precision p. Stop the attempt if h would exceed
p, so all powers of two used to choose h are exact at p digits.
Write v = |r|/2^(p+h), and let
q(t) = sn²(t|m). For 0 < t ≤ 1 the amplitude satisfies 0 < φ ≤ t
since 0 < dn ≤ 1. Thus 0 < q(t) < t². The derivative identities
give q(0) = q′(0) = 0 and

```text
q″ = 2 − 4(1+m)q + 6m q².
```

Integrating q″ ≥ 2 − 8t² twice yields t² − q(t) ≤ 2t⁴/3. The
difference between q″ and 2 − 4(1+m)t² is positive and bounded by
8(2t⁴/3) + 6t⁴ < 12t⁴. Integrating again gives a strict starting
interval with z = v²

```text
0 < q(v) − (z − (1+m)z²/3) < z³.
```

For nonzero |r| below 10^−p use the direct strict bounds
1−r² < sn(r|m)/r < 1, from the same estimate, and
1−r² < cn(r|m), dn(r|m) < 1 for m > 0. The cn bound also holds
for m = 0. This avoids losing the argument when its square underflows.

## Argument doubling and rounding

With directed interval arithmetic, advance p times by the identity

```text
q(2t) = 4q(1−q)(1−m q)/(1−m q²)².
```

Since 0 < |r|/2^h ≤ 1, the three positive square roots of q,
1−q and 1−m q give sn, cn and dn. For each of the last h doublings
track their signs explicitly. With s, c, d denoting the three values
and D = 1−m s⁴, the new values are

```text
sn(2t|m) = 2s c d / D
cn(2t|m) = (c² − s² d²) / D
dn(2t|m) = (d² − m s² c²) / D.
```

Apply odd symmetry to sn before rounding. Start p with 32 guard digits
plus room for the integer part of the period count. Double on disagreement. Round
just inside each strict bound and accept only if the enclosure excludes
zero, both ends yield the same representation and flags, and the rounded
value is outside the open bounds to establish inexactness. The private
work flags are discarded. There is no formal proof of the implementation.

The [generator](../../tools/jacobi_elliptic.py) uses Acb theta-function
ratios at 360 digits with python-flint 0.9.0. It checks the amplitude
against F when |u| ≤ 1. The [tests](../../crates/numkit/tests/jacobi_elliptic.rs)
compare both [reference endpoints](../../crates/numkit/tests/jacobi_elliptic.txt)
in ten rounding modes, including arguments up to 10⁵⁰ and adjacent
inputs around K, 2K, 9K and 10K for m = 1/2. They also cover parity,
identities, endpoint parameters, tiny corrections, underflow, traps
and work limits.

```sh
python3 -B tools/jacobi_elliptic.py
cargo test --locked -p numkit --features special --test jacobi_elliptic
```

The [extended tests](../../crates/numkit/tests/special_precision.rs)
check both the value and status against strict [Arb and Acb brackets](../../tools/special_precision.py).
Precision growth requires available coefficient storage and a working
context within `Context::MAX_PRECISION`. Refinement has no general
termination guarantee at a rounding boundary.
