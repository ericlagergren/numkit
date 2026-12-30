# Binary splitting of the central error function series

For the positive central series in [certified erf](certified-erf.md),
take `z = x² = c/d` with `0 ≤ z ≤ 1`. The sum multiplying
`2x exp(−z)/√π` is

```text
S(z) = Σ u_j
u₀ = 1,   u_j = u_(j−1) × 2c / ((2j+1)d).
```

The terms are nonnegative and nondecreasing in `z` at each fixed
index. This permits evaluating the series at opposite endpoints
of the square enclosure. The integral derivation follows by
expanding `exp(z(1−v²))` and integrating over `0 ≤ v ≤ 1`, with
integration by parts giving the adjacent integral ratio
`2j/(2j+1)`.

## Exact truncation

For the indices `a+1, …, a+n` relative to the term at index `a`,
store the final term ratio and the sum of term ratios over the
same denominator `Q d^n`. Let `P = (2c)^n` be the numerator of the
last ratio, `Q` the product of odd factors, and `T` the numerator
of the sum. For one term `P = T = 2c` and `Q = 2a+3`.
Concatenate two segments of lengths `l` and `r` by multiplying
the `P` and `Q` factors and taking

```text
T = T_left Q_right d^r + P_left T_right.
```

The second term multiplies the right-hand sum by the exact last
term ratio from the left. This proves by induction that the binary
split sums the rational terms exactly. Add one for `u₀`.

## Tail and fixed-point width

Let `m ≥ 2` be the first omitted index. The first ratio is at most
`2/3`, and the ratio at index `j ≥ 2` is at most `1/j`. Thus
`u_m ≤ (2/3)/m!`. For `j ≥ m+1` each ratio is at most `1/3`.
The whole tail is at most `(3/2)u_m ≤ 1/m!`. Choose `m` so that
`m! ≥ 10^w` for working width `w`. A sufficient computable
criterion is `Σ(j=1..m) floor(log10 j) ≥ w`, since each factor
`j` is at least `10^floor(log10 j)`. This criterion has a
finite solution. At `m=w+9` there are already `w` factors of
at least ten, and the others are at least one.

Let `f` be the exact floor of `10^w` times the truncated sum.
After the tail allowance the scaled series lies in `[f, f+2]`.
If a decimal shift first discards a fraction below one, it
leaves the subsequent integer quotient unchanged. The quotient
interval expressed over the product denominator has the same
integer floor.

The [Z3 model](../../proofs/erf_split.py) checks the segment algebra,
ratio and tail inequalities, monotonicity and directed fixed-point
width. The integral derivation and geometric summation give the
analytic steps stated above.

## Applicability

This is the positive hypergeometric factor of erf. Choosing a
nonalternating expansion avoids cancellation. For dense squares the
exact power denominator would grow with input length times term count.
The dispatcher therefore requires a short, exact square and checks
the estimated coefficient width. The unbounded directed recurrence
continues to handle all remaining central arguments. The general
hypergeometric APIs and the incomplete-gamma continued fraction are
unchanged. Their parameters can change sign, terminate, or approach
poles, so this proof does not justify applying the same cutoff there.
