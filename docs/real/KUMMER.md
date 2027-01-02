# Measured confluent hypergeometric function

Call `x.hyp1f1_at(a, b, p)` to enclose M(a, b, x) = ₁F₁(a; b; x) on
an interval or ball. The integer parameters satisfy 0 ≤ a ≤ b with b > 0.
For example, M(1, 2, x) = (exp(x) − 1)/x for x ≠ 0 and its value
at zero is 1. For a = 0 the image is always 1 on a nonempty supported
measurement. For a = b use the certified exponential directly.

Nonpositive b is outside this parameter family and gives
`RealError::Domain`, including when a = 0. The method does not extend
lower parameters through poles by terminating the series. An upper
parameter outside the supported range gives `RealError::Limit`. The
work limits are |x| ≤ 64 and 1 through 256 output digits, even for
the constant case. Empty measurements remain empty after the parameter
and precision checks. Arithmetic errors forming a bound propagate.

## Endpoint selection

For 0 < a < b, the normalized beta integral gives

```text
M(a, b, x) = ∫₀¹ exp(xt) t^(a−1) (1−t)^(b−a−1) dt / B(a,b−a).
```

Indeed, integrating the uniformly convergent exponential series gives
the coefficients (a)ⱼ / ((b)ⱼ j!) using beta moments. The rising
factorial (a)ⱼ is a(a+1)⋯(a+j−1). The integrand is increasing in x
for 0 < t < 1, so it suffices to evaluate the two outward endpoints
of the measurement. Substitution t → 1−t gives Kummer's transformation

```text
M(a, b, −r) = exp(−r) M(b−a, b, r).
```

For r > 0 both factors are positive. Multiply bounds in the same
direction, and use the upper bound 1 from monotonicity. This avoids
an alternating sum even when M is tiny.

## Directed positive series

At r > 0 start at T₀ = 1 and form

```text
Tⱼ = Tⱼ₋₁ r (a + j − 1) / (j (b + j − 1)).
```

Use p + 24 digits and outward rounding for each product, quotient
and sum. The ratio after term j and every subsequent ratio are at
most r/(j+1). Once r ≤ (j+1)/2, the entire tail starting at term j
is bounded by twice an upward bound for that term. Include zero as
its lower bound. Stop on a small term or underflow with this ratio
test, or at j = 768 where it always holds. The result encloses the
image without a promise of adjacent grid endpoints.

The [tests](../../crates/numkit/tests/real/kummer.rs) expand the integer beta weight as a
polynomial. They integrate exp(xt) tʲ by parts, using I₀ = (exp(x)−1)/x
and Iⱼ = (exp(x)−j Iⱼ₋₁)/x at nonzero x. Directed 240-digit bounds
check 48 parameter and argument triples at three output precisions.
Other cases include ±10⁻¹⁰⁰⁰, the largest positive signed 32-bit
parameter, mixed-sign measurements, domain failures and work limits.

```sh
cargo test --locked --features real,solve --test real kummer::
```
