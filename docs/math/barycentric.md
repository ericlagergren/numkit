# Barycentric Lagrange interpolation

[`BarycentricTable`](../../crates/numkit/src/reduction/barycentric.rs)
borrows a nonempty set of rational pairs and fits the unique polynomial
of degree less than the number of nodes. Nodes may arrive in any order.
It sorts references to the samples, leaving the input unchanged. Equal
coordinates, including different representations of the same fraction,
give `ConversionError::Invalid`.

The domain is the closed interval from the smallest to the largest
coordinate. Both endpoints are valid. Extrapolation gives
`ConversionError::Range`. For a single point the only allowed query is
the point itself, with derivative zero.

## Exact weights

For distinct nodes xᵢ with values yᵢ, precompute

    wᵢ = 1 / ∏(xᵢ − xⱼ)   over all j ≠ i.

Each pair contributes a difference to one product and its negative to
the other. The `weights()` slice is in ascending coordinate order.

At a query x between nodes, let tᵢ = wᵢ / (x − xᵢ). Evaluate the
second barycentric formula with exact rational operations

    D = Σ tᵢ
    P = (Σ tᵢ yᵢ) / D
    P′ = (P Σ tᵢ/(x − xᵢ) − Σ tᵢ yᵢ/(x − xᵢ)) / D.

For distinct nodes, D is the reciprocal of the product of all (x − xᵢ),
so it cannot vanish away from a node. At a node xₖ return yₖ directly.
The derivative there uses the limit

    P′(xₖ) = Σ wⱼ (yⱼ − yₖ) / (xₖ − xⱼ) / wₖ   over all j ≠ k.

Use `at` for the exact value and `at_with_derivative` for both results.
`at_decimal` divides the final numerator by the denominator once with
the supplied context, even at knots. Rounded contexts record the
division flags. An unlimited context returns `Inexact` for a repeating
decimal expansion.

## Choosing nodes and limiting work

High-degree interpolation can oscillate between evenly spaced nodes.
When choosing the grid, consider Chebyshev–Lobatto nodes
cos(kπ/(n − 1)) for k = 0 through n − 1 and n ≥ 2. Supply rational
approximations of the coordinates, mapped to the desired interval.
The weights use the supplied coordinates exactly. Insufficient precision
can make two coordinates coincide. To preserve monotonicity between
successive knots, consider [PCHIP](../../crates/numkit/src/reduction/pchip.rs).

Construction uses O(n²) rational operations and O(n) stored fractions.
A value lookup at a knot needs O(log n) comparisons. A derivative or a
query between nodes takes O(n) rational operations. The costs of these
operations depend on component sizes.

The historical `MAX_NODES` (512) and `MAX_COMPONENT_BITS` (65,536)
constants are retained for source compatibility and are no longer
enforced. The table accepts arbitrary node counts and rational
component widths within available memory, returning `ConversionError::Range`
on extrapolation or when table storage cannot be reserved. Component sizes
still grow during construction and evaluation, especially for derivatives.

The [tests](../../crates/numkit/tests/barycentric.rs) compare values and
derivatives against symbolic interpolation on an uneven grid, check
polynomial reproduction at rational approximations to Chebyshev nodes, and
verify grids beyond 512 nodes and 65,536-bit rationals.
