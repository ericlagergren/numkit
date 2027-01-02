# Checking a nonlinear root with a Krawczyk enclosure

[`numkit::real::krawczyk::certify`](../crates/numkit/src/real/krawczyk.rs)
takes one step on a closed box X. All conclusions concern the original
X for that call. The caller supplies a point m in X and a square decimal
matrix R. An approximate inverse of the Jacobian at m is usually effective.
The check uses the supplied entries as exact numbers. No separate bound
on the error of that approximate inverse is required.

Use a continuously differentiable function F on a neighborhood of X.
One callback encloses F(m) in a vector V. The other encloses F′(x)
for **every** x in X in an interval matrix J. Entry (i, j) encloses
the derivative of output i with respect to coordinate j. A Jacobian
sample at m alone can invalidate the result. Both callbacks must account
for any rounding errors.

## Why it works

Compute the following interval expressions with outward rounding.

    D = I − R J
    K = m − R V + D (X − m)
    q = max over rows i of the sum over columns j of max |D[i,j]|

For T(x) = x − R F(x), integrate its derivative along the line segment
from m to x. This segment lies in X. Each entry of the averaged derivative
belongs to the corresponding entry of D, since T′(x) = I − R F′(x)
throughout the box. Consequently T(x) lies in K. Every root of F is a
fixed point of T, so X ∩ K retains every root even if R is singular.
A disjoint coordinate excludes all roots.

If the whole K lies in X and q < 1, T maps a nonempty complete space
into itself and contracts distances in the infinity norm. Indeed, the
same segment argument between any two points bounds their image distance
by q times their original distance. Banach's theorem gives exactly one
fixed point in X. The norm bound also proves R is nonsingular. For any
x in X, a nonzero vector v killed by R F′(x) would satisfy
(I − R F′(x))v = v, contradicting q < 1. Thus R F′(x) is invertible,
and both square factors are invertible. A fixed point of T therefore
satisfies F(x) = 0. This argument allows a boundary root.

Use the **unclipped** K for the inclusion test. With F(x) = x − 2 on
[0, 1], m = 0 and R = 1/2, K = [1, 1.5] and q = 1/2. The intersection
is the singleton 1, yet the true root is outside X. The result is
`Unresolved`. Conversely, R = 0 always gives q = 1, so even exact
inclusion cannot pass the contraction test.

## Cost and failure modes

The box must have at least one coordinate. `krawczyk::MAX_DIMENSION`
comes from the largest addressable square matrix of interval bounds.
Actual storage can run out sooner. Precision ranges from 1 through
`Context::MAX_PRECISION` significant digits per operation. Each
callback runs at most once and receives a fresh context. The remaining work
uses O(N³) interval operations and O(N²) entries. The caller controls callback
cost, input coefficient sizes and the number of refinements. Arithmetic or
callback failure returns an error. A coarse working precision can leave the
test undecided, for example by rounding q = 0.999 up to 1.

For a retry, choose a point in the retained box. Refresh the approximate
inverse if the reported `defect_bound` is too large. The procedure does
not search for candidate points or subdivide around multiple roots.

## Independent checks

The [tests](../crates/numkit/tests/real/krawczyk.rs) compare every nonsingular
2 × 2 matrix with entries from −2 through 2 against exact rational
solutions by Cramer's rule. The 496 cases include certifications,
exclusions and unresolved boxes. Additional cases exercise singular
systems, scalar cosine, empty dimensions, arithmetic overflow and an
analytically known image for a coupled quadratic.

For F(x, y) = (exp(−y) − x, x − y), both root coordinates equal W(1),
where W is the principal Lambert function. Eight successive certificates
at 34 significant digits contain both endpoints of an independent
80-place bracket and reach widths below 10⁻¹⁵. To verify that bracket
with python-flint 0.9.0 and FLINT 3.6.0, run the following code.

```python
from flint import arb, ctx

ctx.prec = 640
n = 56714329040978387299996866221035554975381578718651250813513107922304579308668456
w = arb(1).lambertw()
if not (arb(n) / 10**80 < w < arb(n + 1) / 10**80):
    raise ValueError("Arb could not verify the W(1) bracket")
```

Run the checks from the repository root with
`cargo test --locked --features real,solve --test real krawczyk::`.
