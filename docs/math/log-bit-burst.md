# Certified logarithm at high precision

## Prefix expansion

Reduce the argument to a positive mantissa `m` in `[1, 2)`. Take
`p₀=1`, then `pᵢ = floor(2^k m)/2^k` at successive widths
`k=2, 4, 8, …`, capped by the final working width. Each grid contains
the preceding grid, so `pᵢ₋₁ ≤ pᵢ ≤ m`. For each pair form the exact
rational argument

```text
zᵢ = (pᵢ − pᵢ₋₁)/(pᵢ + pᵢ₋₁).
```

With the two prefix integers aligned to the finer grid, their
difference and sum are the numerator and denominator. Since
`pᵢ + pᵢ₋₁ ≥ 2` and `pᵢ − pᵢ₋₁ ≤ m − pᵢ₋₁`, the chunk
argument is below half a unit of the coarser grid. It also lies in
`[0, 1/3]` since both prefixes lie in `[1, 2)`.

The identity `pᵢ/pᵢ₋₁ = (1+zᵢ)/(1−zᵢ)` gives
`ln(pᵢ/pᵢ₋₁) = 2 atanh(zᵢ)`. The product of quotients telescopes
to the final prefix `p`. Add twice the endpoints returned by the
[shared odd rational kernel](odd-rational-series.md) for each chunk.
The omitted part is `ln(m)−ln(p)`, which lies in `[0, m−p]`
because the logarithm has slope at most one on `[1, 2]`. Since
`m−p` is smaller than one final binary unit, adding one unit at
the upper endpoint covers it. If the input already denotes the
exact final prefix, this omitted part is zero.

## Newton inversion and residual enclosure

For an exact grid value `y` approximating `ln(m)`, let
`q = m/exp(y)` and `r = q−1`. The exact correction is
`ln(1+r)`. For `r ≥ 0` the derivative of `ln(1+t)` on
`[0, r]` lies between `1/(1+r)` and `1`. For `−1 < r ≤ 0`
the derivative on `[r, 0]` lies between `1` and `1/(1+r)`.
Integrating in the appropriate orientation gives

```text
r/(1+r) ≤ ln(1+r) ≤ r.
```

The Newton update `y+r` therefore exceeds `ln(m)` by at most
`r²/(1+r)`. This is quadratic in `r` near zero.

For `0 < E_lo ≤ exp(y) ≤ E_hi`, divide `m` by `E_hi` down
and by `E_lo` up, yielding an enclosure `[Q_lo, Q_hi]` of
`q`. If `Q_lo > 0`, the residual lies between
`l = Q_lo−1 > −1` and `u = Q_hi−1`. The function
`r/(1+r)` increases for `r > −1`. With all endpoint operations
directed outward the certified interval is

```text
[y + l/(1+l), y + u] = [y + 1 − 1/Q_lo, y + Q_hi − 1].
```

This argument permits any Newton seed and any sequence of updates.
The accuracy of each seed only affects how tightly the residual
encloses the final result.

The [Z3 model](../../proofs/log_burst.py) proves the finite quotient
identities, ordering and directed enclosure steps. Nested grid
containment follows from the widths increasing. The derivative bounds
and their integrations justify the analytic inequalities above.

## Native comparison

Run `bash tools/bench-series.sh BASE HEAD` for two revisions that
enable decimal math with `alloc`. For newer revisions, select
`--features apd` in the driver's `build_series` function. When comparing
across the feature split, choose the feature for each archived checkout,
including the Newton exponential revision.
The inputs include a reciprocal, a short fraction, a deterministic
dense mantissa and a value near one. All are in the normalized range
(1,2). The alternative in `tools/bench_series.rs` starts with a
24-digit logarithm, doubles the precision with four digits of overlap,
and evaluates a single downward certified exponential per iteration.
Its successor encloses the other endpoint. The benchmark accepts only
matching rounded representations with matching inexact flags. It checks
the result against prefix evaluation whenever both finish.

The inversion benchmark uses the accelerated exponential from #1298
when that commit is present. Set `EXP_REV` to choose another revision.
The printed exponential revision matters for comparisons. The public
logarithm retains the existing domain handling and final projection
and does not depend on the experimental inversion or on #1298.

### Near one

When the denominator and numerator bit lengths of the original
atanh argument differ by more than `floor(bits/16)`, the argument
is below `2^−floor(bits/16)`. For `bits ≥ 4096` its seventeenth
power is below one working unit. The original recurrence rounds
powers down, so it stops within eight iterations. Keep that path:
the initial Neoverse N2 run on `1 + 10^−(p/2+1)` took 2.71 s at a
million digits, while converting the same input into prefixes took
8.06 s. This dispatch decision changes cost only. The original
directed series error allowance and final rounding check still apply.
