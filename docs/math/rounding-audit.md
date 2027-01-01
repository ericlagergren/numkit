# Rounding audit and failure analysis

The [integration regressions](../../crates/numkit/tests/rounding_audit.rs)
exercise public calls through an ordinary library build. [The independent
checker](../../tools/rounding_audit.py) uses integer fractions and bounds
on omitted series tails. It checks that the actual constants in the Rust
tests lie on opposite sides of three rounding boundaries.

```sh
python3 tools/rounding_audit.py
cargo test --locked -p numkit --features alloc --test rounding_audit
cargo test --locked -p numkit --features alloc --lib --test real --test binary_math
cargo test --locked -p numkit --features alloc --test incomplete_gamma --test inverse_gamma --test decimal_beta --test inverse_beta --test beta_laws --test gamma_distribution
```

## How the earlier review missed these failures

| Blind spot | Why the previous checks passed | What now protects the boundary |
| --- | --- | --- |
| Signed zero | Numeric equality equates the two zero signs. Both stored endpoints could round to negative zero while the interval still included mathematical zero. | Probe the sign bit separately for exact zero, an unresolved zero contact and strictly negative underflow. Cover both destination paths and both radices. |
| Range and retry | Tests asked for an eventual value at ordinary magnitudes. An overflow flag alone does not say whether more precision can help. | Exercise a leading-digit carry, a power, repeated squaring, a negative gamma pole and a small destination exponent range. Check intermediate decisions and terminal errors. |
| Equivalent expressions | Literal shortcuts masked the behavior of a padded argument or a denominator built from arithmetic. Two-sided refinement may never settle an exact directed boundary. | Test equivalent constructions, large symbolic radix shifts, exact roots, exact logarithmic ratios and finite probability polynomials. |
| Shared error | Repeating the same estimate at two widths can repeat the same bias. Nested calls can correctly round an already rounded argument. | Include every transformation in the enclosure. Separate inverse proposals from directed forward checks. Compare against independent rational inequalities at adjacent input grid points. |
| Arbitrary ceilings | Several old tests required a storage failure immediately beyond a local cutoff. They rewarded keeping the cutoff. | Exercise both sides of a removed boundary. Test successful results, rounding direction and flags. Exercise documented domain limits, unresolved decisions and controlled allocation refusal separately. |
| Build configuration | During this repair a test-only constant changed the implicit discriminants used to index packed constants. A library unit test saw a different enum layout. | Give packed values explicit indices and check an inverse through the library as built for downstream callers. |

The initial implementation also treated the point evaluator, the binary
scalar API and distribution wrappers as separate projects. That left gaps
where the same mathematical operation had different guarantees depending
on its entry point. The regression grid now includes direct and transformed
calls. A finite sample can expose a wrong answer. It cannot establish a
worst-case error bound.

## What is established by the new checks

- A point projection at zero includes the canonical positive zero unless
  a strict sign excludes it. A proved one-sided endpoint can decide a
  rounding without narrowing the stored enclosure. Measured intervals
  retain their endpoint semantics.
- For a positive exponential, a proven underflow bound can settle both
  the sign and rounding toward positive infinity. Saturated hyperbolic
  functions use their strict distance from one. Huge periodic arguments
  use an enclosure of a full turn or return the full codomain for a pass.
- Nontrivial binary elementary evaluations use bounded kernels, exact
  reductions or analytic inequalities. Binary gamma uses directed
  log-gamma and a power-of-two scale. At an extremely small odd
  significand the distance from a binary grid boundary can establish
  that the reciprocal and gamma round alike. The [binary shortcut
  regressions](../../crates/numkit/tests/binary_shortcuts.rs) cover tiny
  arguments, binade transitions, midpoint decisions, subnormal outputs
  and exponent range flags.
- See [incomplete gamma](incomplete-gamma.md), [beta](beta.md) and
  [positive distributions](positive-distributions.md) for the positive
  series, tail bounds, scale transformations and inverse checks.
  A numerical search can suggest a quantile. Only a verified bracket
  or exact identity can decide the answer.
- The Real evaluator's work budget counts uncached nodes, reductions
  and series terms. It retains completed nodes and resumes a paused
  pass at its checkpoint, including within nested kernels. An individual
  large integer operation can run to completion before the next checkpoint.

## What remains finite

Contexts still have a maximum exponent, coefficient capacity and room
requirements for intermediate calculations. Exact conversions can require
storage proportional to an exponent gap. Increasing the representable
precision does not guarantee that an allocation will succeed.

The general rational-power shortcut still uses native root degrees and
signed integer powers. A pure radix power has an additional symbolic
path. Other expressions can fall back to enclosing exp and log. Exact
equality of arbitrary real expressions can stay open indefinitely.
A hard exact boundary that lacks a symbolic rule may require prohibitive
work. There is no guaranteed time bound for a refinement pass.

The scope of each special-function proof is documented separately for
[Airy](airy.md), [Bessel](bessel.md), [hypergeometric](hypergeometric.md),
[polygamma](polygamma.md) and [Hurwitz zeta](hurwitz-zeta.md).
Recurrence indices have finite machine widths. Several scalar kernels
retain narrower implementation limits, including [Bessel Y and K](bessel-second.md),
[Fresnel integrals](fresnel.md), [sine and cosine integrals](trig-integrals.md),
[polylogarithms](polylog.md), and [elliptic integrals](elliptic-incomplete.md).
Storage for multivariate methods depends on the representation of [Dirichlet](dirichlet-law.md)
products, [Gaussian](multivariate-normal.md) moments and
[Wishart](wishart.md) matrices. Solver precision, external input size,
polynomial order, panel counts and iteration budgets are separate
controls. A scalar proof does not establish that a measured-set wrapper
or numerical solver has the same domain or precision range.

This audit supplies regression evidence and mathematical error arguments
for selected paths. It is not a formal verification of the crate. In
particular, an arithmetic enclosure alone cannot certify the modeling
error of a regression, an optimizer's global convergence or the
truncation error of an arbitrary quadrature callback.
