# Measured Gauss hypergeometric function

`x.hyp2f1_at(a, b, c, p)` encloses ₂F₁(a, b; c; x) over a complete
interval or ball. The integer parameters must satisfy 0 ≤ a ≤ 16
and 0 ≤ b ≤ c with c positive. The work limits are |x| ≤ 3/4 and
1 through 256 output digits. These restrictions apply to the stated
order of the upper parameters, even though the function is symmetric
in a and b. A nonpositive c gives `RealError::Domain`. Other unsupported
parameters and excessive work give `RealError::Limit`. Arithmetic
errors forming a bound propagate.

For either upper parameter zero the value is 1. For b = c use the
binomial identity (1−x)^(−a). Otherwise the beta integral is

```text
F(a, b; c; x) = ∫₀¹ (1−xt)^(−a) t^(b−1) (1−t)^(c−b−1) dt / B(b,c−b).
```

Expand the first factor in its uniformly convergent binomial series
on |x| ≤ 3/4. The beta moments (b)ⱼ/(c)ⱼ recover the defining series.
The integrand increases with x, so the lower and upper bounds follow
from the corresponding ends of the outward measurement.

## Negative arguments and the tail

Substitution t → 1−t in the integral gives Pfaff's identity

```text
F(a, b; c; x) = (1−x)^(−a) F(a, c−b; c; (−x)/(1−x)).
```

Use this formula at x < 0. For a lower bound, round 1−x up, divide
both 1 and −x by this bound downward, and form the power, series and
final product downward. Reverse those directions for an upper bound.
Both factors are positive and the transformed function is increasing.
Monotonicity also bounds the negative side above by 1.

Work at p + 24 digits. Check the actual rounded series argument r lies
in [0, 3/4]. With upper parameters a and d, starting at T₀ = 1, compute

```text
Tⱼ = Tⱼ₋₁ r (a + j − 1) (d + j − 1) / (j (c + j − 1)).
```

Both b and c−b are at most c. All ratios after term j are bounded by
r (1 + (a−1)/(j+1)). At r ≤ 1/2 and j ≥ 2a this is at most 3/4.
The transformed negative side remains in this case because its exact
argument is at most 3/7. At 1/2 < r ≤ 3/4 and j ≥ 6a the bound is at
most (3/4)(1+1/6) = 7/8. The tail starting at j is therefore between
zero and four or eight times the upward bound for Tⱼ, respectively.

After the ratio test, stop on a small term, underflow or at the
[precision-dependent step count](PFQ.md#precision-dependent-step-count)
9(p+194). At p ≤ 256 this is at most 4050, so both integer products
fit in 64 bits even when c is the largest positive signed 32-bit
integer. The enclosures need not use adjacent grid points. The
parameter and precision restrictions above remain, and arguments
beyond ±3/4 still give `RealError::Limit`. See
[#1085](https://github.com/ericlagergren/numkit/issues/1085).

## Independent checks

The [tests](../../crates/numkit/tests/real/gauss.rs) expand the beta weight as a polynomial.
For its moments substitute u = 1−xt and integrate (1−u)ʲ u^(−a)
from 1−x to 1 with the factor x^(−j−1). For a ≥ c the exponents
are all below −1, so exact rational arithmetic suffices on the
selected inputs. For a = b = 1 and c = 2, the identity
F = −ln(1−x)/x at x ≠ 0 also supplies a check against independent
[mpmath values](../../crates/numkit/tests/hypergeometric.txt). The tests
include both signs, the largest denominator parameter, tiny inputs
and intervals crossing zero. At ±3/4 and 256 digits the exact identity
₂F₁(16,15;16;x) = (1−x)⁻¹⁵ checks the series and the Pfaff transform.

```sh
cargo test --locked --features real,solve --test real gauss::
```
