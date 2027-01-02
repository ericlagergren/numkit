# Dirichlet beta on measured arguments

[`s.dirichlet_beta_at(p)`](../../crates/numkit/src/real/sets/dirichlet.rs) encloses the
Dirichlet L-function for the nonprincipal character modulo four
at any supported positive precision. For example, β(0) = 1/2 and β(1) = π/4.
At five digits the measurement [0, 1] gives [0.5, 0.78540].

## Why two endpoints suffice

For s > 0 let T have the Gamma(s, 1) distribution. Integrating its
density against exp(−2jT) gives the moment (2j+1)⁻ˢ. The partial
geometric sums with ratio −exp(−2T) lie between zero and one.
Taking expectations and using dominated convergence gives

```text
β(s) = 1 − 3^(−s) + 5^(−s) − … = E[1/(1+exp(−2T))].
```

For h > 0 add an independent Gamma(h, 1) variable U. The Laplace
transform of T+U at t ≥ 0 is (1+t)^(−s−h), so T+U has the
Gamma(s+h, 1) distribution. Since U > 0 almost surely and the
integrand is strictly increasing, β(s+h) > β(s). This also holds
at s = 0 by taking T = 0 there. In particular all positive
arguments satisfy 1/2 < β(s) < 1.

Evaluate the lower endpoint with floor rounding and the upper
endpoint with ceiling rounding. Intervals and singleton balls keep
their exact endpoints. For a nontrivial ball check center ≥ radius
before projecting outward at p+16 digits. A lower bound rounded to
zero gives the safe value 1/2. An upper projection overflowing to
positive infinity gives the safe limit 1. The [scalar kernel](../math/dirichlet-beta.md)
uses a bounded polynomial remainder with checked working growth and
requires rounding agreement, with one-sided bounds near 0 and at large
arguments.

## Negative arguments and limits

For isolated negative integers use the continuation β(−k) = Eₖ/2
with signed Euler numbers. All odd k give zero. Even k use exact
integer arithmetic with checked workspace reservation followed by
directed division. The function is entire. A nonsingleton measurement
reaching below zero, an unsupported negative singleton, storage limits
or inconclusive scalar rounding gives `RealError::Limit`. No part of a
measurement is clipped.

The [tests](../../crates/numkit/tests/real/dirichlet.rs) use [Acb character bounds](../../crates/numkit/tests/dirichlet_beta.txt)
and a [near-boundary argument](../../crates/numkit/tests/dirichlet_beta_hard.txt)
from the [generator](../../tools/dirichlet_beta.py). The last case lies
within 10⁻²⁸⁰ of 0.75 in the output and resolves to `[0.74, 0.75]` at
two directed digits once working precision grows past 256. Run
`cargo test --locked --features real,solve --test real dirichlet::`.
