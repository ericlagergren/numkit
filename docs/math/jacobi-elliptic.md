# Jacobi elliptic functions

With `alloc`, the [three Context methods](../../crates/numkit/src/math/jacobi.rs)
accept a real argument u and parameter m, the **squared modulus**. For the
continuous increasing amplitude φ defined by the elliptic integral
F(φ|m) = u with φ(0) = 0, the results are

| Function | Value | m = 0 | m = 1 |
| --- | --- | --- | --- |
| `jacobi_sn(u, m)` | sin φ | sin u | tanh u |
| `jacobi_cn(u, m)` | cos φ | cos u | 1/cosh u |
| `jacobi_dn(u, m)` | dφ/du = √(1−m sin²φ) | 1 | 1/cosh u |

The supported range is |u| ≤ 8 and 0 ≤ m ≤ 1. At u = ±0,
sn preserves the signed zero and cn and dn give one. Also dn is
exactly one when m = 0. These special cases use ordinary context
rounding. NaNs propagate. Infinite operands and signaling NaNs
raise `INVALID_OPERATION`.

Nontrivial evaluations require 1 through 96 requested digits.
Finite inputs outside the supported range, excessive precision and
unresolved evaluations return quiet NaN with `INSUFFICIENT_STORAGE`.

## Initial enclosure

Reduce |u| to at most one with h ≤ 3 halvings, then halve another
p times at working precision p. Write v = |u|/2^(p+h), and let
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

For nonzero |u| below 10^−p use the direct strict bounds
1−u² < sn(u|m)/u < 1, from the same estimate, and
1−u² < cn(u|m), dn(u|m) < 1 for m > 0. The cn bound also holds
for m = 0. This avoids losing the argument when its square underflows.

## Argument doubling and rounding

With directed interval arithmetic, advance p times by the identity

```text
q(2t) = 4q(1−q)(1−m q)/(1−m q²)².
```

Since 0 < |u|/2^h ≤ 1, the three positive square roots of q,
1−q and 1−m q give sn, cn and dn. For each of the last h doublings
track their signs explicitly. With s, c, d denoting the three values
and D = 1−m s⁴, the new values are

```text
sn(2t|m) = 2s c d / D
cn(2t|m) = (c² − s² d²) / D
dn(2t|m) = (d² − m s² c²) / D.
```

Apply odd symmetry to sn before rounding. Start p 24 digits above
the requested precision and double up to 256 working digits. Round
just inside each strict bound and accept only if the enclosure excludes
zero, both ends yield the same representation and flags, and the rounded
value is outside the open bounds to establish inexactness. The private
work flags are discarded. There is no formal proof of the implementation.

The [generator](../../tools/jacobi_elliptic.py) uses Acb theta-function
ratios at 360 digits with python-flint 0.9.0. It checks the amplitude
against F when |u| ≤ 1. The [tests](../../crates/numkit/tests/jacobi_elliptic.rs)
compare both [reference endpoints](../../crates/numkit/tests/jacobi_elliptic.txt)
in ten rounding modes, including adjacent inputs around zeros of sn
and cn. They also cover parity, identities, endpoint parameters, tiny
corrections, underflow, traps and work limits.

```sh
python3 -B tools/jacobi_elliptic.py
cargo test --locked -p numkit --features alloc --test jacobi_elliptic
```
