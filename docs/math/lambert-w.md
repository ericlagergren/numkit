# Real Lambert W

The [Decimal implementation](../../crates/numkit/src/math/lambert.rs) with
`alloc` solves w exp(w) = x. The two solutions coincide at x = −1/e.
For example, at −0.1 the principal result is about −0.111833 and the
lower result is about −3.577152.

| Method | Input | Result |
| --- | --- | --- |
| `Context::lambert_w0` | x ≥ −1/e | w ≥ −1, preserving signed zeros and positive infinity |
| `Context::lambert_wm1` | −1/e ≤ x < 0 | w ≤ −1 |
| `Context::lambert_wm1` | either signed zero | negative infinity with `DIVISION_BY_ZERO` |

Inputs outside these domains signal `INVALID_OPERATION` and return a quiet
NaN. NaNs follow the Context propagation rules. Since −1/e has no finite
decimal representation, a rounded decimal approximation to it can lie on
either side of the domain boundary. Near this boundary the solver compares
the exact input with directed bounds on exp(−1). An unresolved comparison
returns a quiet NaN with `INSUFFICIENT_STORAGE`.

## Iteration and result check

Write u = |x|, t = |w| and s = sign(x). The map t exp(s t) is increasing
on each principal branch and decreasing for the lower branch. Near the
turning point a first estimate for |t − 1| is √(2(1 − e u)). Elsewhere
the solver starts with a magnitude or logarithmic estimate. It uses Newton
steps on t exp(s t) = u or on ln(t) + s t = ln(u) for large t. Bisection
replaces steps that leave the working interval.

Rounded Newton residuals only guide the search. Before returning a result
the solver checks a fresh interval around the candidate. It uses directed
[certified exponentials](../../crates/numkit/tests/certified_exp.rs) and
exact products to check the two endpoint inequalities on the chosen branch.
At the largest magnitudes, squaring exp(s t / 4) twice keeps exponential
arguments in range. The two endpoints must round to the same representation
and raise the same inexact flags in the caller's context.

For tiny inputs on the principal branch, 0 < x − W₀(x) < 2x². When the
bound is smaller than both the input's last place and the destination grid
by several orders of magnitude, a perturbation below x gives the rounding
direction directly, including at a midpoint.

Nontrivial calls require a finite precision of at most 512 digits. Each
attempt allows 48 Newton or bisection steps. The working precision starts
48 digits above the request and doubles up to 2,048 digits. Each directed
exponential has a 4,096-place budget. The algorithm may fail to resolve
inputs near a branch point or a rounding boundary within these limits.
Such failures signal `INSUFFICIENT_STORAGE` with a quiet NaN. There is no
universal guarantee of success or formal proof of the bounds.

The [reference generator](../../tools/lambert_w.py) cross-checks mpmath
at 240 and 340 digits. The [tests](../../crates/numkit/tests/lambert_w.rs)
cover both branches, all ten rounding modes and the exponent extremes.
