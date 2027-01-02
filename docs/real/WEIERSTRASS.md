# Weierstrass ℘ on a measured box

[`x.weierstrass_p_at(&g2, &g3, p)`](../../crates/numkit/src/real/sets/weierstrass.rs) encloses
℘(x; g₂, g₃) with three independent real measurements. Use 1 through
96 digits and the local work window |g₂ x⁴| ≤ 4 and |g₃ x⁶| ≤ 4.
This window includes both signs of the invariants and the degenerate
limits at zero discriminant. The function is even in x.

On this whole box ℘ decreases with |x| away from zero and increases
with either invariant. Its minimum therefore uses the argument of
greatest magnitude and both lower invariant endpoints. Its maximum
uses the nearest argument to zero and both upper endpoints.

The only pole in this window is at x = 0. A nonzero argument and
zero in the same measurement give a partial ray unbounded above.
For example, with both invariants zero, the function is 1/x², so
[−2, 1] gives [1/4, +∞). A singleton zero gives `Undefined` and
an empty measurement gives `Empty`.

## Monotonicity

Fix x > 0. In the [scalar Laurent series](../math/weierstrass-p.md)
write A = g₂x⁴/4 and B = g₃x⁶/4, so |A|, |B| ≤ 1. Then

```text
x² ℘(xt) = 1/t² + Σ_{n≥1} cₙ(A,B) t^(2n)
c₁ = A/5
c₂ = B/7
cₙ = 3 Σ_{j=1}^{n−2} cⱼ cₙ₋₁₋ⱼ / ((n−2)(2n+3))  for n ≥ 3.
```

Every monomial Aⁱ Bʲ in cₙ has a nonnegative coefficient and
2i + 3j = n+1. The first two terms have the stated weights, and
each product in the recurrence adds its factors' weights to n+1.
Put dₙ = cₙ(1,1). Then |cₙ| ≤ dₙ ≤ 2⁻ⁿ. For the last inequality
the first two cases are immediate. Induction bounds each product by
2^(1−n), so the n−2 products give at most 6·2⁻ⁿ/(2n+3).
These bounds also justify termwise differentiation near t = 1.

The recurrence gives d₃ = 1/75, d₄ = 3/385 and
d₅ = (2/375 + 1/49)/13. Consequently

```text
S = Σ_{n≥3} (n+1)dₙ
  ≤ 4d₃ + 5d₄ + 6d₅ + Σ_{n≥6} (n+1)2^−n
  = 4d₃ + 5d₄ + 6d₅ + 8/32 < 0.36.
```

At t = 1 the two coefficient derivatives are bounded in magnitude
by (n+1)dₙ/2 and (n+1)dₙ/3 by the monomial weights. This summable
majorant permits differentiation on the box. The derivative of
x²℘(x) with respect to A is at least 1/5−S/2 > 0, and with respect
to B at least 1/7−S/3 > 0. Both scalings of the invariants are positive.

For the argument derivative, hold x and the invariants fixed and
differentiate in t at one. This gives

```text
x³ ℘′(x)/2 = −1 + Σ_{n≥1} n cₙ ≤ −1 + 1/5 + 2/7 + S < 0.
```

## Work limits and checks

Intervals and singleton balls retain their endpoints. Other balls
project outward at p+24 digits. The original argument determines pole
contact. If only projection includes zero, return `RealError::Unresolved`.

Check the largest |x| with the largest |g₂| and |g₃| before the two
range probes. These corners can differ. For nonzero x and g, let
e = adjusted(g) + k adjusted(x). Then
10^e ≤ |g x^k| < 10^(e+k+1). For −k ≤ e ≤ 0 compute the exact
product with at most 1024 coefficient digits per operand and at most
7168 product digits. A projected corner outside the work window,
excessive work, failed scalar rounding or overflow gives
`RealError::Limit`. Increasing precision can help if projection
widened the box past a boundary. The scalar endpoint method allows
256 working digits and uses strict Laurent bounds and duplication.
Two zero invariants use [the reciprocal power method](../math/roots.md).

The [tests](../../crates/numkit/tests/real/weierstrass.rs) check [Acb periods](../../tools/weierstrass_p.py),
zero-discriminant formulas, exact cancellation near the pole and
[171 samples across eight boxes](../../tools/weierstrass_ranges.py).
To reproduce with python-flint 0.9, run from the repository root.

```sh
python3 -B tools/weierstrass_ranges.py | diff -u crates/numkit/tests/real/weierstrass_ranges.txt -
cargo test --locked --features real,solve --test real weierstrass::
```
