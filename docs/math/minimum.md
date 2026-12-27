# Bounded minimization

[`Decimal::brent_minimize`](../../crates/numkit/src/minimum.rs) takes
finite ordered endpoints, a working precision, an absolute tolerance,
a budget for interior evaluations and a callback. It needs only function
values. Use it when the objective decreases strictly until it reaches
its minimum, then increases strictly. The minimum may occupy an interval
or occur at either endpoint.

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
