# Certified arctangent by prefix expansion

The kernel works with an exact rational argument `x` in `[0, 1/2]`.
Let `p₀=0`, and let `pᵢ = floor(2^k x)/2^k` for widths
`k=2, 4, 8, …` up to the desired working width. These grids are
nested, and `pᵢ₋₁ ≤ pᵢ ≤ x`. When the aligned prefix integers
are `a = S pᵢ`, `b = S pᵢ₋₁` with `S = 2^k`, take

```text
tᵢ = S(a − b)/(S² + ab) = (pᵢ − pᵢ₋₁)/(1 + pᵢpᵢ₋₁).
```

The rational `tᵢ` is nonnegative and at most `pᵢ − pᵢ₋₁ ≤ 1/2`
since the denominator on the right is at least one. Each difference
is smaller than the preceding prefix grid unit. Thus the arguments
shrink as the prefix widths increase. The principal angles
`atan(pᵢ)` and `atan(pᵢ₋₁)` lie between zero and `π/4`.
The tangent of their difference is exactly `tᵢ`, and the difference
lies on the principal branch. Therefore

```text
atan(pᵢ) − atan(pᵢ₋₁) = atan(tᵢ).
```

The sum telescopes to the arctangent of the last prefix. Apply the
[odd rational kernel](odd-rational-series.md) to each chunk and add the
endpoints. By `0 < 1/(1+x²) ≤ 1`, the omitted tail `atan(x)−atan(p)`
lies between zero and `x−p < 2^(−k)`, where `p` is the last prefix.
Add one binary unit to the upper endpoint and convert both endpoints
outward to the decimal grid.

The [Z3 model](../../proofs/atan_burst.py) checks the rational difference
formula, branch denominator and order inequalities, and the final
directed conversion. The argument above establishes branch selection,
telescoping and the derivative bound on the discarded part.

The implementation cancels the shared shift before forming the
denominator. With prefix integers A, B on grids of widths e and h
respectively, the argument is
`(A − B·2^(e−h))·2^h / (2^(e+h) + AB)`.
When the odd-series bound needs only one term, direct integer division
gives its scaled floor. Widening it by the same one unit below and two
above as in the split evaluator accounts for the tail and flooring.
This last-window shortcut also applies to the logarithm.
