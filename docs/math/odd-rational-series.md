# Binary splitting for odd rational series

The kernel encloses either `atanh(a/b)` or `atan(a/b)` with
`0 ≤ a/b ≤ 1/2` in units of `1/S`, where `S = 2^bits`.
Write `x = a/b` and take the sign `σ = 1` for atanh or `σ = −1` for atan.
With `m` terms the truncation is

```text
x × Σ(i = 0 .. m−1) σ^i × x^(2i)/(2i+1).
```

For a segment starting at index `lo`, reset the power and sign to zero
and positive respectively. For a segment of length `n`, represent
its sum as `T/(B Q)`, where `B` is the product of its odd divisors,
`Q = b^(2n)` and `P = a^(2n)`. A leaf takes `T = b²` and
`B = 2lo+1`. When joining left and right segments, the powers in the
right segment carry the factor `P_left/Q_left` and the signs carry
`σ^length_left`. Over the product denominator the join numerator is

```text
T_left B_right Q_right + σ^length_left P_left B_left T_right.
```

This gives the relative partial sum by induction on segment length.
Adjacent terms in an alternating segment decrease in magnitude. Each
pair starting with a positive term contributes a nonnegative amount,
as does any final unpaired positive term. Thus the subtraction in the
join has a nonnegative result.

The derivative at a point `u` is `1/(1−σu²)`. The finite geometric
identity leaves the signed derivative remainder
`σ^m u^(2m)/(1−σu²)`. Throughout `0 ≤ u ≤ x` its magnitude is at most
`x^(2m)/(1−x²)`. The fundamental theorem of calculus bounds the error
in the truncated function by `x × x^(2m)/(1−x²)`. For any integer
`k ≥ 1` with `x ≤ 2^(−k)`, choosing `2mk ≥ bits` gives
`S x^(2m) ≤ 1`. Since `x/(1−x²) ≤ 2/3`, the tail costs less than
one unit. If the scaled truncation has integer floor `f`, the exact
scaled result is between `max(0, f−1)` and `f+2`.

The [Z3 model](../../proofs/odd_rational.py) checks the finite algebra,
the alternating pair, the pointwise remainder comparison and the
fixed-point interval on unbounded real arithmetic. The geometric
identity, induction over segments and integration are used as described above.

```sh
python3 tools/proof_inventory.py z3
```

At 4096 working bits and above, keep the reciprocal specialization
and test for other compact ratios by Euclidean division. The successive
convergent denominators increase, so once one exceeds a word the input
cannot reduce to a word denominator. The bound applies only to dispatch.
Other inputs and unaddressable tree sizes retain the original evaluator.

Regenerate the directed MPFR fixtures with
`python3 -B tools/certified_series_vectors.py odd`. Run the checks with
`cargo test --release --locked --features apd --test certified_series`.
For native timings, see the [feature selection for each revision](log-bit-burst.md#native-comparison)
before running `bash tools/bench-series.sh BASE HEAD`.
It times the complete operation once per process and compares outputs
when both finish. Set `PRECISIONS` (space-separated) and `TIMEOUT`
(seconds per evaluation) to adjust the run. A timeout gives no timing.
