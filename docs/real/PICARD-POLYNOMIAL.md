# Validate a proposed ODE trajectory

[`picard::validate_polynomial`](../../crates/numkit/src/real/picard/polynomial.rs) validates a
polynomial approximation P to a solution of y′ = f(t,y). Use the same
[closed input box, candidate tube and field contract](PICARD.md) as
`enclose_step`. The caller supplies exact finite decimal coefficients
in descending order for each state coordinate. An empty slice means
zero. The method differentiates those polynomials directly. A Taylor
model remainder that bounds values alone gives no derivative guarantee.

For starting time a and ending time b, set h = b − a and

    t(s) = a + s h,    0 ≤ s ≤ 1.

This normalization also covers backward steps. If a = b only s = 0
is relevant. The routine validates the inputs, reports the initial
box unchanged for both path and endpoint, and bounds the distance to
P(0). It uses no field calls and reports zero residual, zero scaled
Lipschitz bound and zero panels in this case.

## Bounding a residual

For a nonzero step let X be the initial box and B the whole tube.
The field is continuously differentiable on a neighborhood of the
product of the closed time interval and B. Each callback must enclose
the field, time partial derivative and state Jacobian J on all
requested inputs, including any uncertain but fixed parameters.
Use the infinity norm throughout. Compute upper bounds E and L on

    sup over x in X of ‖x − P(0)‖,
    |h| sup over (t,y) in the product of ‖J(t,y)‖∞.

L uses the maximum absolute row sum over the original tube. It can
exceed one. On each closed dyadic panel of the normalized time axis,
bound the residual and its derivative,

    R(s) = P′(s) − h f(t(s),P(s)),
    R′(s) = P″(s) − h [ h ∂f/∂t + J P′(s) ].

Evaluate the polynomial and both derivatives by simultaneous interval
Horner recurrences. Tighten the first derivative and the value using
the mean value theorem around the exact panel midpoint m. Require
these state enclosures to fit B before calling the field on them.
Use outward time intervals intersected with the original time domain.
Intersect the direct residual range on the panel with

    R(m) + (s − m) R′(panel).

The maximum component magnitude over all panels gives an upper bound
ρ on ‖R‖. This step can capture cancellation between the two functions.
For example, for y′ = t on [0,2], P(s) = 2s², direct subtraction
on the whole normalized interval gives [−4,4]. Both the midpoint
residual and the residual derivative vanish, proving ρ = 0.

## Why the error bound establishes a solution

Form the uniform bound r = (E + ρ) exp(L). Require the enclosure
of P over all panels, enlarged by [−r,r] in every coordinate, to
be contained in B. Failure gives `RealError::Unresolved`. This check
is essential because no derivative bound is assumed outside B.

For each fixed initial value x and field, consider the continuous paths
z satisfying ‖z(s) − P(s)‖ ≤ β(s), with

    β(s) = (E + ρ s) exp(L s) ≤ r.

These paths lie in B. This is a nonempty closed set, containing P.
The normalized Picard operator is

    (A z)(s) = x + ∫₀ˢ h f(t(u),z(u)) du.

Subtract the polynomial identity P(s) = P(0) + ∫₀ˢ P′(u) du. Since
B is convex, the mean value bound on J and the residual guarantee

    ‖(A z)(s) − P(s)‖ ≤ E + ∫₀ˢ (L β(u) + ρ) du ≤ β(s).

The last inequality follows from β(0) = E and
β′(s) = L β(s) + ρ exp(Ls) ≥ L β(s) + ρ. Thus A preserves the set.
In the weighted norm

    ‖z‖* = sup over s of exp(−(1+L)s) ‖z(s)‖,

the set remains complete because the weight is bounded away from zero.
Applying the same Lipschitz bound to two paths and integrating the
weight gives contraction factor at most L/(1+L), strictly below one.
The fixed point solves the normalized ODE. Continuous differentiability
gives local uniqueness, hence the solution on this interval is unique.
This argument justifies both existence and the reported uniform error
for every allowed realization. It does not assume a solution already
exists throughout the step.

## Numerical work

Use up to 8 coordinates, degree at most 16 in each, 1–128 significant
digits and depth 0–6. External values may contain at most 4,096
coefficient digits each. Use p + 24 digits for the callback contexts
and all working enclosures. Bound exp(L) by outward
`Interval<Decimal>::exp_with`, which calls `Context::exp_certified`.
When E + ρ is positive, L above 1024 gives `RealError::Limit` before
exponentiation. If E and ρ both vanish the radius is exactly zero.
No exponential is needed, including for large L. Intermediate overflow
or failed scalar certification can still produce an arithmetic error.

The scalar bounds remain at working precision. The path and endpoint
enclosures round outward to p digits, clipped to the original tube
and the returned path respectively. A successful nonzero step with
m = 2^depth panels makes 1 + 2m field calls. The work outside those
calls and the exponential is O(m(N² + N d)) interval operations in
dimension N and degree d. Working storage is O(N²).

The [tests](../../crates/numkit/tests/real/picard_polynomial.rs) include polynomial solutions
in both directions, a coupled system, an approximate exponential,
the nonlinear equation y′ = y², and an independent factorial series
check on tiny errors amplified by exp(1024).

```sh
cargo test --locked -p numkit --features alloc --test real -- picard_polynomial:: picard::
```
