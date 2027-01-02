# Generalized hypergeometric series on measurements

`x.hyp_pfq_at(top, bottom, digits)` encloses the ordinary generalized
hypergeometric series over an interval or ball. Write p and q for the
respective lengths of the upper and lower parameter lists. Both can
be empty, giving ₀F₀(x) = exp(x). For example, `top = [-2]` and an
empty lower list give (1 − x)². Over [−1, 2] the result includes the
interior minimum zero as well as both endpoint values.

Each list has at most four entries. Upper parameters are integers in
[−64, 16] and lower parameters are integers in [1, 16]. A nonpositive
lower parameter gives `RealError::Domain` even if it also appears in
the upper list. The evaluator does not cancel poles. It checks the
lengths before examining either list.

| Series | Maximum absolute argument |
| --- | ---: |
| Any terminating series | 16 |
| Nonterminating with p ≤ q | 16 |
| Nonterminating with p = q+1 | 3/4 |

Other orders, unsupported parameters, precision outside 1 to 256
digits and work beyond these bounds give `RealError::Limit`.
Arithmetic failures propagate. Original endpoints or ball components
are checked before rounding, then both outward endpoints are checked.
Even a tiny radius around 3/4 exceeds the p = q+1 nonterminating
budget. Supported empty measurements remain empty.

## Polynomial part

Starting with T₀ = 1, the term recurrence is

```text
Tⱼ = Tⱼ₋₁ x Nⱼ / Dⱼ
Nⱼ = ∏ (a + j − 1)     over upper parameters a
Dⱼ = j ∏ (b + j − 1)   over lower parameters b.
```

An upper parameter −m with m ≥ 0 makes Tₘ₊₁ zero. The least such m
is the polynomial degree, including when p > q+1. Otherwise truncate
as below. Evaluate the polynomial by directed interval Horner steps
at digits + 128 working digits. Each step scales by Nⱼ / Dⱼ, reversing
the endpoints for negative Nⱼ, then multiplies by x and adds one
with interval fused multiply-add. Split inputs crossing zero before
evaluation and take the hull afterwards. Reusing x in several steps
can widen the bounds. No monotonicity assumption is needed.

## Uniform infinite tail

For nonterminating series all parameters are positive. Let r be
the largest absolute outward endpoint on the current side of zero.
The argument zero gives one. Otherwise the absolute terms are
bounded by their values at r. After term k, every numerator factor
is at most k+16. Pair each with a denominator factor at least k+1,
including the factorial step when p = q+1. The remaining q+1−p
denominator factors are each at least k+1. Thus for k ≥ 96 the
ratio of consecutive majorant terms satisfies

```text
r Nₖ₊₁ / Dₖ₊₁ ≤ r (1 + 15/(k+1))^p / (k+1)^(q+1−p)
              ≤ (16/97) (112/97)^4 < 1/2    if p ≤ q
              ≤ (1/4)   (112/97)^4 < 1/2    if p = q+1 and r ≤ 1/4.
```

For p = q+1 and 1/4 < r ≤ 3/4 the same estimate at k ≥ 384 gives

```text
r Nₖ₊₁ / Dₖ₊₁ ≤ (3/4) (400/385)^4 < 7/8.
```

Compute the majorant with upward rounding. For d requested digits,
stop at the first j meeting the applicable threshold (j ≥ 96 or j ≥ 384)
with bound Bⱼ ≤ 10^(−d−32). By geometric summation, the absolute tail
starting at j is at most 2Bⱼ in the first two cases and 8Bⱼ in the
last case. Add the symmetric error interval to the polynomial of
degree j−1, then round the enclosure outward. This controls absolute
truncation error. Accuracy relative to the result can be poor near
zeros.

## Precision-dependent step count

For j ≥ 96 the exact positive majorant term bⱼ satisfies

```text
bⱼ ≤ binomial(j+15,15)^4 (3/4)^j.
```

Indeed, each paired product through j is at most (16)ⱼ/j!, where
(16)ⱼ is the rising factorial. This gives the binomial factor.
For p ≤ q an extra factorial compensates for r up to 16, since
j! ≥ (j/e)^j implies 16^j/j! ≤ (16e/j)^j < (3/4)^j.
For the [Gauss series](GAUSS.md), (b)ⱼ/(c)ⱼ ≤ 1 leaves just one
binomial factor, also after replacing b with c−b.

Use L = d+32 here and L = d+24 for Gauss. The
[shared step bound](../../crates/numkit/src/real/hypergeometric.rs)
is J = 9(L+170). Since d ≤ 256, J ≤ 4122. The following integer
inequalities give bⱼ < 10^(−L−1) at j = J.

```text
binomial(J+15,15)^4 ≤ (4137^15 / 15!)^4 < 10^169
(3/4)^9 < 1/10
```

While the products and quotients stay normal, the two upward roundings
per step at 25 or more digits increase the bound by a factor at most
(1 + 10⁻²⁴)^(2J) < 2. The stopping test still checks the computed
majorant. If it cannot certify the requested tail within J steps, the
general series returns `RealError::Limit`. The factors Nⱼ and Dⱼ fit
in signed 64 bits because 4137⁵ < 2⁶³.

The parameter, domain and precision restrictions remain. In particular,
3/4 is a supported evaluation boundary inside the convergence disk.
The method does not attempt analytic continuation or decide convergence
at |x| = 1. Lifting these limits is tracked in
[#1085](https://github.com/ericlagergren/numkit/issues/1085).

## Independent checks

The [tests](../../crates/numkit/tests/real/pfq.rs) check polynomial identities, a geometric
series against rational values, and [Arb bounds](../../crates/numkit/tests/real/pfq.txt)
for 22 signed cases at 7, 34, 68 and 256 digits. The
[generator](../../tools/pfq.py) rounds Arb endpoints outward to
multiples of 10⁻²⁹⁰ and cross-checks them with mpmath. From the
repository root with python-flint 0.9 and mpmath 1.3 installed, run

```sh
python3 tools/pfq.py | diff -u crates/numkit/tests/real/pfq.txt -
cargo test --locked --features real,solve --test real pfq::
```
