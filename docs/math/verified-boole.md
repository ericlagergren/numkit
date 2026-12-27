# Verified Boole integration

Use [`Decimal::integrate_boole`](../../crates/numkit/src/adaptive/boole.rs)
for a real integrand with a continuous sixth derivative on a finite closed
segment. Two callbacks describe the same integrand. The value callback
encloses the value at a supplied singleton. The other encloses the sixth
derivative **everywhere on the supplied panel**, including endpoints.
Missing a pole or underestimating either bound can invalidate the result.

The method shares the [adaptive scheduler](../../crates/numkit/src/adaptive.rs)
with [verified Simpson integration](verified-integral.md). It splits the
panel with the widest area enclosure, intersects child derivative bounds
with inherited bounds and retains the intersection of complete integral
enclosures. Disjoint enclosures give an error.

## Signed remainder

For a panel of width h and five equally spaced values f₀ through f₄
including the endpoints, form

    Q = (h/90) (7f₀ + 32f₁ + 12f₂ + 32f₃ + 7f₄).

If D encloses the sixth derivative on the panel, a valid enclosure is

    Q − h⁷ D / 1,935,360.

The implementation combines both terms over the common denominator
1,935,360. It multiplies the weighted sum by 21,504, subtracts h⁶ D,
multiplies by h and rounds only the final division outward at the
panel precision. The nodes, widths, weighted numerators and sums of
panel endpoints use exact decimal arithmetic within storage limits.
Large exponent gaps can make this expensive. The returned endpoints
can have more digits than the panel precision.

### Derivation

Normalize first to [0,4] and let L(f) be the integral minus Boole's
estimate. Substituting the monomials xᵏ for k from 0 through 5 gives
zero in each case. Applying L to Taylor's formula with integral
remainder gives

    L(f) = ∫₀⁴ K(t) f⁽⁶⁾(t) dt,
    K(t) = L((x − t)₊⁵)/120,

where the positive part is max(0, x − t) and L acts on x. Replacing
(x − t)₊⁵ by (t − x)₊⁵ changes the argument by a polynomial of degree
five. Thus K is symmetric about 2 and for 0 ≤ t ≤ 2,

    720 K(t) = t⁶ − (4/15) (7t⁵ + 32(t − 1)₊⁵).

This is nonpositive on [0,1]. For 1 ≤ t ≤ 2 divide by t⁵ to obtain

    F(t) = t − 28/15 − (128/15) (1 − 1/t)⁵.

The ratio (t − 1)⁴/t⁶ increases on [1,2] and is at most 1/64,
so F′(t) ≥ 1 − (640/15)/64 = 1/3. Therefore F(t) ≤ F(2) = −2/15.
This proves K ≤ 0 on the whole panel.

For x⁶, L(x⁶) = −128/21. Hence ∫₀⁴ K(t) dt = L(x⁶)/720 = −8/945.
Scaling to width h multiplies this coefficient by (h/4)⁷, giving
the signed remainder above. Multiplying an interval D by this negative
coefficient reverses its endpoints.

## Work and accuracy

For s splits and distinct integration endpoints there are exactly
5 + 4s value calls and 1 + 2s derivative calls. Each child reuses three
values from its parent. At most 1 + s panels are active. Reversed
endpoints negate the final integral and equal endpoints return zero
without sampling. The caller limits splits, precision and callback work.
Both stopping reasons retain certified bounds. Only
`IntegralStop::Tolerance` proves that the full width meets the tolerance.

The [tests](../../crates/numkit/tests/verified_integral/boole.rs) use
exact polynomial integrals through degree six and a degree-18 example
that vanishes at every sample after one split. The sixth derivative
bound keeps its positive integral enclosed. The tests also compare
against the same [512-bit Arb references](../../tools/verified_integral.py)
as the Simpson checks. At 24 working digits on [0,1], the observed counts
were

| Integrand | Integral | Width goal | Splits | Value calls | Sixth derivative calls |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 / (1 + x²) | π / 4 | 10⁻⁸ | 7 | 33 | 15 |
| 1 / (1 + (32x − 16)²) | atan(16) / 16 | 10⁻⁸ | 45 | 185 | 91 |
| 1 / (x + 0.001) | ln(1001) | 10⁻⁷ | 46 | 189 | 93 |

Reproduce from the workspace root.

```sh
cargo test --locked -p numkit --features alloc --test verified_integral boole -- --nocapture
```
