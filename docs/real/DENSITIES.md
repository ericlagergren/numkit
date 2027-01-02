# Standard normal and Cauchy densities

The [measured density methods](../../crates/numkit/src/real/densities.rs) work with 1 through
4096 significant digits and finite intervals or balls.

| Method | Density at x | Maximum |
| --- | --- | --- |
| `RealSet::normal_pdf_at(p)` | exp(−x²/2)/√(2π) | 1/√(2π) |
| `RealSet::cauchy_pdf_at(p)` | 1/(π(1+x²)) | 1/π |

For example, on [−1, 1] the standard normal density at five
significant digits is enclosed by [0.24197, 0.39895]. The peak
is at zero and the minimum occurs at both ends.

## Distances and work

Each density is even and strictly decreasing in |x| for |x| > 0.
For an interval, use the larger absolute endpoint for the lower
density bound. For the upper bound use zero if present, otherwise
the smaller absolute endpoint. A ball with center c and radius r
has absolute distances from max(0, |c|−r) through |c|+r. Compute
the first downward and the second upward. A positive overflow of
the sum permits zero as a lower density bound. A downward overflow
of the difference saturates at a valid lower distance.

Empty measurements give `Empty`. Nonempty inputs have full domain
coverage. Work at w = p + 40 digits before rounding outward. The
[Machin series](../../crates/numkit/src/real/series.rs) uses at most 8w + 18 terms. The normal
density uses directed square roots and
[certified exponentials](../math/certified-exp.md) with a
budget of 16,384 working places. For Cauchy at |x| > 1, compute
t = 1/|x| and then t²/(π(1+t²)), so the original large argument
is never squared. Arithmetic and certification failures propagate.
The bounds need not be adjacent.

## Positive underflow

The full decimal context has

```text
Emin = −999999999999999999
Etiny = Emin − p + 1
δ = 10^Etiny.
```

Here δ is the smallest positive output. Throughout the supported
precisions Etiny ≥ −1000000000000004094. When |x| ≥ 3 × 10⁹,
x²/2 ≥ 4.5 × 10¹⁸. Since ln 10 < 3, the standard normal density
is then below 10^(−1.5 × 10¹⁸) < δ. This sufficient cutoff avoids
forming huge squares. Smaller arguments can also underflow during
directed evaluation.

For Cauchy let e be the adjusted decimal exponent of nonzero |x|.
Since |x| ≥ 10^e, the density is less than 10^(−2e). If 2e ≥ −Etiny,
it too lies below δ. When either test holds at the nearest distance,
the whole density range is enclosed by [0, δ]. When it holds only
at the farthest distance, retain the upper bound from the near side.

## Evidence

The [tests](../../crates/numkit/tests/real/symmetric_pdf.rs) use [Arb](../../tools/symmetric_pdf.py)
on both signs through 256 digits. One input gives a normal density
near 3.5δ at p = 7. A rational check brackets π independently at
161 powers of ten for Cauchy. Other cases include both sides of
the reciprocal switch, the large-argument cutoffs, signed zero,
interior peaks and overflowing ball endpoints.

From the repository root with python-flint 0.9, run

```sh
python3 tools/symmetric_pdf.py | diff -u crates/numkit/tests/real/symmetric_pdf.txt -
cargo test --locked --features real,solve --test real -- symmetric_pdf:: normal:: cauchy::
```
