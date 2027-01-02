# Weierstrass elliptic function

With `special`, [`Context::weierstrass_p(x, g2, g3)`](../../crates/numkit/src/math/weierstrass.rs)
uses real invariants g₂ and g₃ and the normalization

```text
℘′² = 4℘³ − g₂℘ − g₃
℘(x) = 1/x² + O(x²) near zero.
```

The domain is |g₂ x⁴| ≤ 4 and |g₃ x⁶| ≤ 4. This neighborhood of the
origin has no other poles. It includes the limits at zero discriminant.
The implementation does not reduce arguments by periods.

Both signs of zero give positive infinity and `DIVISION_BY_ZERO`.
NaNs propagate. Signaling NaNs and infinite inputs raise
`INVALID_OPERATION`. Two zero invariants give 1/x² via
[`pow_ratio`](roots.md) with its own limits and exact-context rules.
Unsupported finite arguments,
unresolved rounding and exhausted arithmetic limits return quiet NaN
with `INSUFFICIENT_STORAGE`.

## Strict Laurent bounds

Because the function is even, consider x > 0. Define A = g₂ x⁴/4,
B = g₃ x⁶/4 and M = max(|A|, |B|). For 0 < M ≤ 1 the normalized
series is

```text
x² ℘(xt) = 1/t² + Σ cₙ t^(2n)
c₁ = A/5
c₂ = B/7
cₙ = 3 Σ cⱼ cₙ₋₁₋ⱼ / ((n−2)(2n+3))     for n ≥ 3 and 1 ≤ j ≤ n−2.
```

The recurrence follows by matching coefficients in ℘″ = 6℘² − g₂/2.
Induction bounds |cₙ| by M/2ⁿ. For n ≥ 3 the sum of n−2 products
gives at most 6M²/((2n+3)2ⁿ) < M²/2ⁿ. Thus the series converges
past t = 1 and the tail after two terms is strictly below M²/4 in
magnitude there.

The tail is positive even for unlike signs of the invariants. Write
f(t) = x² ℘(xt) − 1/t² and t⁴ h(t) = f(t) − c₁ t² − c₂ t⁴.
Then h(0) = 0 and the differential equation gives

```text
(t⁸ h′)′ = 6t⁴ f(t)².
```

Since f cannot vanish identically for M > 0 and h is analytic at
zero, integration twice yields h(t) > 0 for 0 < t ≤ 1. The leading
sum A/5 + B/7 therefore gives a strict lower bound for x² ℘(x) − 1,
including when those terms cancel.

## Argument doubling

At working precision p, first halve x ⌈p/2⌉ times by scaling A and B
down by corresponding powers of 16 and 64. Apply the Laurent bounds
to the reduced argument. With q = x² ℘(x) and r = q − 1 at the
current argument, the duplication identity becomes

```text
r(2x) = r(x) + (A(3q² + A) + 9Bq) / (q³ − Aq − B).
```

Every doubling starts at |A| ≤ 1/16 and |B| ≤ 1/64. Here the
bounds above give 0.98 < q < 1.02 and a positive denominator.
Retaining r separately preserves the sign of tiny corrections near
the pole. Restore the full scale by multiplying A by 16 and B by 64
per step. Finally form (1+r)/x² with outward decimal arithmetic.

Begin p 32 digits above the request and double on disagreement. Require the enclosure to exclude zero. Round just inside
both strict endpoints and require agreement on flags and representation,
with the rounded value outside the open bounds to establish inexactness.
There is no formal proof of the implementation.

## Reference checks

The [generator](../../tools/weierstrass_p.py) uses python-flint 0.9.0
at 375 digits. It isolates the cubic roots, constructs the periods
using complete elliptic integrals, checks the recovered invariants
and calls Acb's lattice-based ℘. For g₂ = 3 and g₃ = ±1 it uses
the corresponding sine and hyperbolic sine formulas.
The [tests](../../crates/numkit/tests/weierstrass_p.rs) compare both
[reference bounds](../../crates/numkit/tests/weierstrass_p.txt)
in all ten rounding modes and cover evenness, scaling, tiny corrections,
zero discriminant, overflow, traps and limits.

```sh
python3 -B tools/weierstrass_p.py
cargo test --locked -p numkit --features special --test weierstrass_p
```

The [extended tests](../../crates/numkit/tests/special_precision.rs)
check both the value and status against strict [Arb and Acb brackets](../../tools/special_precision.py).
Precision growth requires available coefficient storage and a working
context within `Context::MAX_PRECISION`. Refinement has no general
termination guarantee at a rounding boundary.
