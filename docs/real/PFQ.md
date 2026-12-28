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
| Nonterminating with p = q+1 | 1/4 |

Other orders, unsupported parameters, precision outside 1 to 256
digits and work beyond these bounds give `RealError::Limit`.
Arithmetic failures propagate. Original endpoints or ball components
are checked before rounding, then both outward endpoints are checked.
Even a tiny radius around 1/4 exceeds the p = q+1 nonterminating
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
              ≤ (1/4)   (112/97)^4 < 1/2    if p = q+1.
```

Compute the majorant with upward rounding. Stop at the first
j ≥ 96 with bound Bⱼ ≤ 10^(−digits−32), returning `RealError::Limit`
if no such index is found by j = 1536. At this cap the integer products
above are bounded in magnitude by 1551⁵, within signed 64 bits.
The sum from j onward has magnitude at most 2Bⱼ by geometric summation.
Add [−2Bⱼ, 2Bⱼ] to the polynomial of degree j−1, then round the final
enclosure outward. This controls absolute truncation error. Accuracy
relative to the result can be poor near zeros.

## Independent checks

The [tests](../../crates/numkit/tests/real/pfq.rs) check polynomial identities, a geometric
series against rational values, and [Arb bounds](../../crates/numkit/tests/real/pfq.txt)
for 16 signed cases at 7, 34, 68 and 256 digits. The
[generator](../../tools/pfq.py) rounds Arb endpoints outward to
multiples of 10⁻²⁹⁰ and cross-checks them with mpmath. From the
repository root with python-flint 0.9 and mpmath 1.3 installed, run

```sh
python3 tools/pfq.py | diff -u crates/numkit/tests/real/pfq.txt -
cargo test --locked --features alloc --test real pfq::
```
