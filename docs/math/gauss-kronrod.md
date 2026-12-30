# Adaptive Gauss–Kronrod quadrature

Use [`Decimal::gauss_kronrod`](../../crates/numkit/src/gauss_kronrod.rs)
for finite intervals, particularly when the integrand is smooth and
expensive to evaluate. Reversing the limits negates the answer. Equal
limits give exact zero without calling the integrand.

## Embedded rules

The 15-point Kronrod rule includes all seven nodes of the Gauss rule.
For each panel form the midpoint m = a/2 + b/2 and half-width
h = b/2 − a/2 with fused products so the full span need not fit.
Evaluate the callback at m + hx for each node x. Through 64 output
digits, nodes and weights come from the 90-digit
[table](../../crates/numkit/src/kronrod.txt). Columns are x, Gauss weight
and Kronrod weight. A zero Gauss weight marks a Kronrod-only sample.

The [generator](../../tools/kronrod.py) computes the seven Legendre nodes
and adds roots of the monic even degree-eight Stieltjes polynomial E₈
such that P₇E₈ is orthogonal to powers through degree seven. Symmetry
gives all even powers for free. Solving the moment equations for the 15
weights and retaining 90 significant digits gives the checked-in table.
The generator checks the rounded moments against the analytic integrals
of monomials through degrees 13 and 23 respectively, to 87 decimal
places. Regenerate with `python3 tools/kronrod.py` and mpmath 1.3.0.

Above 64 digits, up to `Context::MAX_PRECISION − 24`, the solver refines
the seven positive nodes dynamically at working precision p + 24 from
the 90-digit table seeds using precision-doubling Newton updates on the
exact integer polynomials 16 P₇(x) and D E₈(x), where
D = 4,854,324,041 clears the denominators of E₈. The zero node is exact,
negative nodes follow by symmetry, and the weights follow from the
closed-form Christoffel and Kronrod formulas before checking strict
ordering, positivity and both weight sums against 2.

Each callback receives a fresh nearest-even context at p significant
digits. Nodes can carry more digits to preserve small endpoint distances
on translated intervals: coordinates gain one digit for each place by
which the largest endpoint’s adjusted exponent exceeds that of h,
subject to `Context::MAX_PRECISION` and available storage. For a
singularity at b use `cx.sub(&b, x)` directly before rounding x or
forming products. Check arithmetic conditions of concern in the callback
and return a finite sample. The solver never samples a panel endpoint.

[DecimalDot](../../crates/numkit/src/reduction/big/stream.rs) accumulates
the weighted products exactly. Both rules and the weighted absolute sum
use p + 24 digits for finalization and multiplication by h. The next
split replaces the panel with the largest absolute difference between
rules. Streaming sums remove the old contributions exactly and add
the two new ones. The reported integral rounds to p significant digits.

## Stopping tests

- `discrepancy` sums the absolute panel differences. Taking the absolute
  value before addition avoids cancellation between panels.
- `roundoff` multiplies the Kronrod estimate of the integral of |f| by
  10¹⁻ᵖ. This can signal loss of relative accuracy under cancellation.
- `Converged` means both indicators are within the positive absolute
  tolerance. Neither bounds the actual error. Narrow peaks, rapid
  oscillation and singularities can fool both rules. Split at known
  trouble spots. For validated bounds see
  [interval range integration](../../crates/numkit/src/adaptive.rs).

The first panel costs 15 evaluations. Each split needs 30 more and
increases the panel count by one. The caller sets separate `u32` split
and evaluation budgets, and chooses positive precision p with
p + 24 ≤ `Context::MAX_PRECISION`. Choose budgets according to the time
and memory available; the queue uses memory proportional to the number
of active panels, and failed reservations or insufficient storage for
the requested precision return `ConversionError::Range`. A work limit
returns the last complete estimate, or none before the first complete
panel. `Resolution` means that coordinate precision exceeded
`Context::MAX_PRECISION`, nodes could no longer be separated or the
estimated noise was too large after the discrepancy met tolerance.

## Evaluation counts at matched accuracy targets

The [tests](../../crates/numkit/tests/kronrod.rs) use the same callbacks,
working precision and requested absolute tolerance on [0, 1] as the
[tanh–sinh comparison](https://github.com/ericlagergren/numkit/pull/514).
Both methods reported convergence and met the requested absolute error
against the analytic integrals. The reference for the two-sided
singularity is π truncated to 60 decimal places from Arb. The table
gives **callback count and observed absolute error**. Zero indicates
agreement with the reference at the returned precision. The two
one-sided inverse roots gave matching counts and rounded errors.

| p | Tolerance | Integrand | Exact integral | Gauss–Kronrod | Tanh–sinh |
| ---: | ---: | --- | --- | ---: | ---: |
| 20 | 1e−12 | x⁴ | 1/5 | 15, 0 | 321, 0 |
| 20 | 1e−12 | 1/√x or 1/√(1−x) | 2 | 2,535, 1.18e−13 | 161, 0 |
| 20 | 1e−12 | 1/√(x(1−x)) | π | 5,175, 1.42e−13 | 161, 3.74e−20 |
| 20 | 1e−12 | ln(x) | −1 | 1,125, 4.93e−14 | 161, 0 |
| 36 | 1e−26 | x⁴ | 1/5 | 15, 0 | 641, 0 |
| 36 | 1e−26 | 1/√x or 1/√(1−x) | 2 | 23,055, 1.04e−28 | 321, 0 |
| 36 | 1e−26 | 1/√(x(1−x)) | π | 47,235, 1.04e−28 | 321, 4.20e−36 |
| 36 | 1e−26 | ln(x) | −1 | 10,425, 4.38e−29 | 321, 0 |

One polynomial panel sufficed. On these singular integrands, tanh–sinh
needed many fewer evaluations. These counts exclude the cost of computing
nodes and weights and do not establish a wall-time crossover.

Run the following commands in their respective checkouts. The
measurements use the independent tanh–sinh implementation at
[46602157](https://github.com/ericlagergren/numkit/commit/466021573023efcb52120d7c699ffc91cca91d64).

```sh
cargo test --locked -p numkit --features alloc --test kronrod analytic_examples -- --nocapture
cargo test --locked -p numkit --features alloc --test tanh_sinh analytic_examples_and_node_reuse -- --nocapture
```
