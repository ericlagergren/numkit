# Hypergeometric limit function on measurements

`x.hyp0f1_at(b, p)` encloses ₀F₁(; b; x) over the entire interval or ball.
For example, the image of [−64, 0.125] at b = 1 and p = 16 lies within
[−1, 1.13]. A negative argument can give oscillations between endpoints.
The enclosure includes those interior values.

For more upper or lower parameters and terminating polynomials, see
[generalized hypergeometric series](PFQ.md).

The integer parameter must be positive. Zero and negative integers are
poles of the parameter family and give `RealError::Domain`. The work
limits are 1 to 256 output digits, |x| ≤ 64 and at most 256 terms on
each side of zero. Exceeding a limit gives `RealError::Limit`, without
clipping the measurement. Both the original input and the outward
working bounds are checked. Empty measurements remain empty for
supported parameters and precision.

For the related [confluent function ₁F₁](KUMMER.md), use
`x.hyp1f1_at(a, b, p)` with integer 0 ≤ a ≤ b and b positive.

## Remainder bound

Write (b)ⱼ for the rising factorial. At a fixed x, the series terms
satisfy T₀ = 1 and Tⱼ = Tⱼ₋₁ x / (j (b + j − 1)). Use the largest
absolute endpoint r of the outward argument to bound |Tⱼ| from above
by rʲ / (j! (b)ⱼ), rounding each multiplication and division upward at
p + 24 digits. Stop at the first index j where the bound is at most
10^(−p−16) and (j + 1)(b + j) ≥ 128. Every subsequent ratio is at most
64 / 128. Twice the bound for |Tⱼ| therefore bounds the entire omitted
tail starting at j, uniformly over the input.

Evaluate the polynomial through degree j − 1 with directed interval
division and fused multiply-add in Horner order, then add the symmetric
remainder interval. The stopping tolerance controls absolute series
error. Near a zero the relative accuracy may be much lower. Work at
higher precision to distinguish a small value from zero.

For the related [Gauss function ₂F₁](GAUSS.md), use
`x.hyp2f1_at(a, b, c, p)` on measurements in [−3/4, 3/4].

## Handling oscillations

For t ≥ 0, ₀F₁(; b; −t) is the mean of cos(2√t u) against a normalized
density proportional to (1 − u²)^(b−3/2) on (−1, 1). This density is
integrable even at b = 1. Substituting v = u² gives the even moments

```text
E[u^(2j)] = B(j + 1/2, b − 1/2) / B(1/2, b − 1/2)
          = (1/2)ⱼ / (b)ⱼ.
```

Integrating the uniformly convergent cosine series term by term and
using (1/2)ⱼ = (2j)! / (4ʲ j!) recovers the series above. The mean
lies in [−1, 1]. For nonnegative arguments all terms are nonnegative
and the sum is at least 1. Split at zero, apply these restrictions to
their respective sides, take the hull and round outward to p digits.

The [tests](../../crates/numkit/tests/real/hypergeometric.rs) use exact rational forward sums,
samples inside intervals and balls, and independent high-precision
[Bessel values](../../crates/numkit/tests/bessel.txt). They use the identities
₀F₁(; n+1; ±x²/4) = n! (2/x)ⁿ times Iₙ(x) for the positive argument
or Jₙ(x) for the negative argument, including two points on opposite
sides of the first positive zero of J₀.

## Integer-order Bessel functions

`x.bessel_j_at(n, p)` and `x.bessel_i_at(n, p)` enclose the ordinary
and modified Bessel functions of the first kind on the entire measured
interval or ball. They require |n| ≤ 256, |x| ≤ 16 and 1 to 256 digits.
The order limit applies even at zero. Work outside these limits gives
`RealError::Limit`. Negative arguments and orders are supported.

For m = |n|, use

```text
Jₘ(x) = (x/2)ᵐ / m! × ₀F₁(; m+1; −x²/4)
Iₘ(x) = (x/2)ᵐ / m! × ₀F₁(; m+1;  x²/4).
```

The outward square divided by four lies in [0, 64]. The same series
kernel as above bounds the normalized factor. Multiply the signed
factors x/(2j) for 1 ≤ j ≤ m at p + 24 digits to enclose the prefactor
without constructing a large factorial. A negative argument reverses
the sign for odd m. A negative order reverses it again for J of odd
order only. Both functions equal one at zero for order zero and vanish
there for every other supported order.

Split measurements crossing zero before forming the powers. For
example, I₋₁ on [−3, 1] extends below −3.95 and above 0.56, while I₂
on the same domain is nonnegative. For J, the normalized factor can
change sign, even within a single branch. The Laurent coefficient of
zᵐ in exp(xz/2) exp(−x/(2z)) equals the Jₘ series. On the unit circle
the product is exp(i x sin θ) with modulus one. The coefficient is a
Fourier average against exp(−i m θ), so |Jₘ(x)| ≤ 1. Intersect the
directed J result with [−1, 1] before taking the hull. The independent
ranges of the two factors can still make a wide enclosure.

The [Bessel tests](../../crates/numkit/tests/real/bessel.rs) check signed reference values,
interior extrema, cancellation across the first zero of J₀ and a
tiny input at order 256 with output near 10⁻¹²⁸⁰⁵⁸⁴.
