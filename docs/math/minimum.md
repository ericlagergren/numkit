# Bounded minimization

[`Decimal::brent_minimize`](../../crates/numkit/src/minimum.rs) takes
finite ordered endpoints, a working precision, an absolute tolerance,
a budget for interior evaluations and a callback. It needs only function
values. Use it when the objective decreases strictly until it reaches
its minimum, then increases strictly. The minimum may occupy an interval
or occur at either endpoint.

For an unconstrained objective with an explicit gradient, see
[limited-memory BFGS](lbfgs.md).

The callback receives a fresh decimal context with the requested precision
and nearest-even rounding on every call. It must produce finite values.
A callback error stops the search immediately. Both endpoints are
evaluated as supplied, from left to right. A singleton needs one call.
Otherwise, a successful search makes exactly `2 + result.iterations` calls,
even when the interval already meets the requested tolerance. A budget
of zero therefore compares just the endpoints.

For sums of squared residuals with a supplied Jacobian, see
[nonlinear least squares](nonlinear-fit.md).

## Search

Keep the best sample x and two other samples w and v. When their abscissas
are distinct, fit a quadratic relative to x. Write h = w − x, k = v − x,
q = k (f(w) − f(x)) and r = h (f(v) − f(x)). The vertex displacement is

    (k q − h r) / (2 (q − r)).

Accept a convex fit only when the arithmetic gives a finite candidate
in the interval and the step shortens the reference distance by at
least half. After a golden step this reference is the length of the
side just searched. After interpolation it is the preceding step length.
When the vertex comes within a quarter tolerance of x, probe that
distance toward the larger side to help delimit a stationary point.

Otherwise, move approximately 0.382 of the distance from x to the farther
endpoint. The two fixed decimal weights approximate the golden section
and add to one exactly. A fused weighted sum avoids forming a difference
that might overflow. If rounding places the trial on an endpoint or x,
try the next representable argument toward that endpoint. Check the
other side too before reporting exhausted resolution.

Cut the search interval at the worse of the two samples. Keep x on ties.
A new best sample at the first interior trial can initially leave the
interval unchanged. The procedure caches the best value without an extra
callback when it returns.

## Interpreting the result

| Stop | Meaning |
| --- | --- |
| `MinimumStop::Tolerance` | The width of the interval, rounded toward positive infinity, is at most the requested tolerance. |
| `MinimumStop::Resolution` | Neither side of the best sample offers another interior point at this precision. |
| `MinimumStop::Limit` | The budget for interior evaluations was exhausted. |

Zero tolerance requests the available resolution. For a singleton
the width already meets zero tolerance. The width pertains to the
argument. It gives no direct bound on the error in the function value.

Under the shape assumption above and reliable comparisons, the interval
retains at least one minimizer. Rounding, noise or multiple local minima
can invalidate that inference. For example, adding a large constant to
a small squared residual can make distinct samples appear equal. Use
guard digits or compare the residuals directly. The search does not
certify global optimality.

The [tests](../../crates/numkit/tests/minimum.rs) check analytic optima,
including the minimizer of (x² − 2)² on [0, 3] by squaring the returned
endpoints exactly. They also cover flat objectives, a corner, endpoint
minima, extreme exponents, evaluation counts and callback failures.

See R. P. Brent, *Algorithms for Minimization without Derivatives*,
chapter 5, 1973.

## Several variables

Use [`Decimal::nelder_mead`](../../crates/numkit/src/minimum/simplex.rs)
for unconstrained local search. Supply one initial coordinate and one
signed step per variable. Choose steps on the scale at which each
coordinate can affect the objective. The method constructs a simplex
of dimension n from the start and n axis displacements. Every displacement
must change its coordinate in the requested direction after rounding.
The vertices occupy O(n²) decimal values.

The search sorts vertices by increasing objective, retaining their order
on ties. Let c be the centroid excluding the worst point w. Column means
use exact sums and a single final rounding. The reflection is 2c − w.
A new best reflection triggers an expansion to 3c − 2w. A reflection
between the best and second worst replaces the worst directly if it
strictly improves on the second worst.

Otherwise the method tries a contraction. When reflection improves
on w, try (3c − w)/2 and require a value at least as good as the
reflection. Otherwise try (c + w)/2 and require a strict improvement
on w. If contraction fails, move each other vertex halfway toward the
best. Each trial uses fused coordinate combinations and a fresh
nearest-even context for its callback.

The evaluation budget includes initialization, so it must cover at
least n + 1 calls. A budget stop retains the best observed point even
during a partial expansion or shrink. A resolution stop means shrinking
would move no vertex at this precision. A tolerance stop checks two
absolute spreads relative to the best vertex, rounded upward. Every
coordinate difference must meet the argument tolerance and every
objective difference must meet the value tolerance.

The simplex can collapse away from a minimum. Try different starting
points, step sizes or higher precision to check a result. The
[tests](../../crates/numkit/tests/nelder_mead.rs) compare an exact
sequence of probes with SciPy, minimize the Rosenbrock function and
a coupled quadratic, and exercise ties and stopping conditions.

See Lagarias, Reeds, Wright and Wright, “Convergence Properties of the
Nelder–Mead Simplex Method in Low Dimensions,” SIAM Journal on
Optimization 9(1), 112–147 (1998).
