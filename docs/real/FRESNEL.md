# Normalized Fresnel integrals on measurements

`x.fresnel_c_at(p)` and `x.fresnel_s_at(p)` enclose the integrals of
cos(πt²/2) and sin(πt²/2) respectively from 0 to every x in an interval
or ball. For example, on [0, 2] the maximum of C is C(1) ≈ 0.77989
and the maximum of S is S(√2) ≈ 0.71397. Neither maximum occurs at
an endpoint.

Use 1 to 256 significant digits and |x| ≤ 16. The evaluator checks
the original endpoints or ball components before rounding and checks
the entire outward interval at p + 16 digits. It returns
`RealError::Limit` on unsupported work or if a point evaluation
cannot certify both rounding directions. Arithmetic errors propagate.
Empty measurements remain empty at supported precision.

## Finding the range

Both functions are odd. Split measurements crossing zero and reflect
negative inputs, negating and reversing the output bounds. On each
nonnegative part [a, b], include both endpoints and check the following
positive stationary arguments.

| Function | Stationary points |
| --- | --- |
| C | √m for odd m in 1 through 255 |
| S | √m for even m in 2 through 256 |

Use the outward interval from a² rounded down to b² rounded up to
select the integers m. A rounded equality includes the turn even if
the original endpoint was just outside. Only the first two selected
turns need evaluation. To see why, substitute u = t². Between two
successive stationary squares the change in the integral is

```text
∫[m, m+2] g(πu/2) / (2√u) du
```

where g is cosine or sine. Shifting u by two negates the trigonometric
factor and strictly decreases the positive weight. Successive changes
therefore alternate in sign with strictly decreasing magnitude, so
each later extremum lies between its two predecessors. This also
applies when an outward square includes an extra turn. Each side uses
at most four point evaluations, each in two rounding directions.

At a turn, `Context::sqrt_round` brackets √m by l and h using floor
and ceiling. Both Fresnel derivatives have magnitude at most one.
Enlarge the value at l by the upward-rounded h − l on both sides.
Take the hull of the candidate intervals and round outward to p digits.

## Point bounds and checks

The [scalar kernels](../../crates/numkit/src/math/fresnel.rs) compute directed
bounds for the integrated Taylor series. They bound π/2 via the
[Chudnovsky series](../../crates/numkit/src/math/constants.rs), use the
alternating tail once magnitudes decrease, and increase working precision until
the rounding and inexactness tests agree. The tiny-input path uses
the leading term with a strictly negative magnitude correction.
The scalar limits are 1,024 working digits and 4,096 series advances
per attempt. Each point evaluation uses fresh floor and ceiling
contexts. Directed underflow is allowed. A failed certification,
overflow or nonfinite result stops the range evaluation.

The [tests](../../crates/numkit/tests/real/fresnel.rs) compare the output with
[point references](../../crates/numkit/tests/fresnel.txt) and
[range references](../../crates/numkit/tests/real/fresnel_ranges.txt). The independent
[generator](../../tools/fresnel_ranges.py) checks membership using
exact rational squares, then evaluates **every** included turn and
both endpoints with Arb. The windows include both signs, the full
interval, exact stationary endpoints and four squares that round to
a stationary square at the lowest supported precision.

From the repository root with python-flint 0.9 installed, run

```sh
python3 tools/fresnel_ranges.py | diff -u crates/numkit/tests/real/fresnel_ranges.txt -
cargo test --locked --features real,solve --test real fresnel::
```
