# Development roadmap

Use the [API reference](../../SUPPORT.md) for current behavior. These
notes track the work that grew out of the [original milestone](https://github.com/ericlagergren/numkit/commit/ac33ae7306ca43b14deb5630568621dd5c1bf45b).
Names under **Proposed** are design sketches. They can change before
implementation.

Two examples motivate the work. A fraction just above 1.245 should round
to 1.25 in cents, even when an intermediate decimal would lose the small
excess. An interval that crosses a rounding boundary should tell the
caller that the answer is still uncertain.

Use the [testing plan](testing.md) to audit existing APIs and to set the
correctness and performance checks for each milestone.

## Current roadmap

Use [issue #435](https://github.com/ericlagergren/numkit/issues/435) as
the live tracker for priorities, open proposals and review status.
The tables below summarize merged work in this checkout, including
[`numkit::real`](../real/README.md) and the [integrations](../../integrations/README.md).
Each linked implementation has its own domain and work limits.

**First milestone reached.** The [balance example](../../crates/numkit/examples/balance.rs)
certifies that 100 × exp(1/20) rounds half-even to **105.13**. At three
working digits the evaluator returns the last bounds and `Stop::Precision`.
The [decision tests](../../crates/numkit/tests/real/decision.rs) check both outcomes.

| Stage | Available now | Remaining work |
| --- | --- | --- |
| V1–V3 | [Measured sets](../../crates/numkit/tests/real/sets.rs), [adaptive evaluation](../../crates/numkit/tests/real/adaptive.rs), certified decisions, [affine arithmetic](../../crates/numkit/tests/real/affine.rs) and [Taylor models](../real/TAYLOR.md) | Carry dependencies and partial domains through more composed expressions. Extend [boundary checks](../../crates/numkit/tests/real/review_regressions.rs) to final flags. |
| V4 | [Direct decimal ball arithmetic and chain measurements](../ball-arithmetic.md), [geometry](../../crates/numkit/tests/ball_geometry.rs) and a [compact radius experiment](../../crates/numkit/tests/compact_ball.rs) | Keep [compact radii](../ball-arithmetic.md#choosing-the-radius-precision) opt-in. Compare enclosure width and cost on more workloads before changing defaults. |
| V5 | [Measured elementary functions](../../crates/numkit/tests/real/measured_functions.rs), [atan2](../../crates/numkit/tests/real/atan2.rs), [powers and logarithms](../../crates/numkit/tests/real/powers.rs) | Share reductions and error bounds across real expressions, measured sets and balls. |
| V6 | [Complex boxes](../complex-boxes.md) support arithmetic, modulus, square root, argument, log, powers, exp, sin, cos, tan and tanh | Extend inverse and hyperbolic functions with explicit cut and pole tests. |
| V7 | [Gaussian error functions](../real/EVIDENCE.md#gaussian-error-functions), [normal tails](../../crates/numkit/tests/real/normal.rs) and [quantiles](../../crates/numkit/tests/real/normal_inverse.rs) | Enclose more special functions, distribution tails and inverses. |
| V8 | [Real ball polynomials and series](../real/EVIDENCE.md#formal-power-series) include analytic bounds for exp, sin, cos, reciprocal and log. [Complex ball polynomials](../real/EVIDENCE.md#complex-ball-polynomials) and [formal series](../real/EVIDENCE.md#complex-formal-series) enclose coefficients. [Complex products](../real/EVIDENCE.md#complex-product-remainders) also bound discarded terms. | Bound analytic tails for complex elementary functions, including near poles and cuts. |
| V9 | [Scalar interval Newton](../real/EVIDENCE.md#scalar-interval-newton-certificates), [Krawczyk certificates](../krawczyk.md) and [exact real root counts](../../crates/numkit/tests/sturm_counts.rs) with multiplicities | Certify complex disk counts and root clusters under coefficient uncertainty. |
| V10 | [Verified Simpson integration](../math/verified-integral.md), [real polynomial integrals with signed remainders](../real/EVIDENCE.md#integrals-of-ball-polynomials) and [complex polynomial segments](../real/EVIDENCE.md#complex-segment-integrals) | Extend validated quadrature, piecewise paths and integrals of composed functions. |
| V11 | The array adapter verifies [real](../../integrations/arrays/README.md#verified-interval-linear-systems) and [complex](../../integrations/arrays/README.md#verified-complex-linear-systems) solves and inverses. It encloses [determinants](../../integrations/arrays/README.md#verified-interval-determinants) and [matrix products](../../integrations/arrays/README.md#verified-interval-matrix-products). | Increase supported dimensions and test certificate widths against exact solutions. |
| V12 | [Exact, Arb and Acb reference cases](../real/EVIDENCE.md) and a reproducible cost report | Extend independent checks to new domains and measure time to a specified accuracy. |

## Status by area

The area pages describe the original milestones. Follow the links in
**Available now** for evidence of later additions.

| Area | Available now | Proposed work |
| --- | --- | --- |
| [Rational arithmetic](ratios.md) | R1–R7 include exact and simplest float input, [directed binary output](../../crates/numkit/tests/rational_binary.rs), fused arithmetic and mergeable reductions | Compare rational-to-binary rounding directly against MPFR. |
| [Decimal formats](decimal.md) | BID and DPD round [mixed-width arithmetic](../../SUPPORT.md#choosing-a-floating-point-destination), [division](../../SUPPORT.md#mixed-width-floating-point-division), [square roots](../../crates/numkit/tests/destination_sqrt.rs) and [sums or differences of products](../../crates/numkit/tests/destination_products.rs) once at the destination width with `core` alone. [Scaled products](../../crates/numkit/tests/scaled_products.rs) and [augmented operations](../../crates/numkit/tests/augmented.rs) are available. | Evaluate wider formats and additional overflow policies. |
| [Rust and external systems](ecosystem.md) | [Directed binary conversions and shortest round-trip input](../../SUPPORT.md#converting-binary-floating-point-values), [Parquet scalar codecs](../../crates/numkit/tests/parquet.rs), [adapters](../../SUPPORT.md#integrations) and [parallel reductions](../../integrations/rayon/tests/reductions.rs) | Test nullable, sliced Parquet columns with Arrow and extend query and database conformance checks. |
| [Numerical guarantees](enclosures.md) | [Extended intervals](../../SUPPORT.md#extended-intervals), balls and operation-specific [certified exp](../math/certified-exp.md) and [logarithms](../math/certified-log.md) | Extend interval operations and rounding proofs by domain. |
| [Algorithms](algorithms.md) | [All nine Hyndman–Fan quantiles and frequency weights](../../crates/numkit/tests/quantiles.rs), [weighted moments](../../crates/numkit/tests/weighted_moments.rs), [complex branches](../math/complex-decimal.md), [jets](../../crates/numkit/tests/jet.rs) and [reverse differentiation](../../crates/numkit/tests/reverse.rs) | Extend dated cash flows, bond schedules and tests of clustered roots. |

[Issue #246](https://github.com/ericlagergren/numkit/issues/246) tracks
kernel performance separately, including squares, transform plans, prepared
divisors and vector instructions.

## Milestones and follow-up work

The [original plan](https://github.com/ericlagergren/numkit/pull/327)
groups the work by dependency. The area pages link to individual tests
and describe the limits of each implementation.

1. **First usable APIs** covered R1, D1, E1 and unique interval rounding.
2. **Exact input and output** added R2–R4, D3, E2–E4 and N1–N2.
3. **Arithmetic across formats** added R5–R7, D4–D5 and N3–N4.
4. **Verifiable elementary functions** connected N5 and N6 to D2.
5. **Extended mathematics** added N7 and the first five
   [math families](enclosures.md#additional-math-packages). Later work
   added [integer-order Bessel functions](../math/bessel.md),
   [real Airy functions](../math/airy.md) and [Riemann zeta](../math/riemann-zeta.md)
   on documented domains. Further work includes larger orders, scaled
   values and wider argument ranges.

The area pages link to the tests for each extension. Query engines,
archives and migration adapters live in separate workspace packages under
[`integrations/`](../../integrations/README.md).

## Dependencies

1. **Input and output.** R2 supplies the component view for E3. R3
   supplies direct rounding for callers that need bounded decimals. E2
   extends text conversion without changing the canonical Serde format.
2. **Arithmetic.** R4 supplies endpoint choices for R5. R6 precedes
   mergeable R7 reductions. D3 supplies quotient decisions for D4.
   D5 can develop independently until target-scale finalization.
3. **Numerical guarantees.** N5 starts with exp, then ln and log10.
   N6 supplies bounds for powers and logarithms. D2 attaches native
   conditions. Check status and exactness separately from numerical value.
4. **Applications.** N7 builds on subdivision and enclosures. Keep
   quadrature error separate from decimal rounding. The
   [additional families](enclosures.md#additional-math-packages) each need
   their own domain, resource and accuracy contract. A1 cash flows need
   `compound` first. A2 regression reuses the exact covariance state.

Keep optional dependencies out of core builds. Check previously written
bytes when a binary format changes.

## Regression checks

Run from the repository root. The individual pages link to focused
tests. [Verification](../../VERIFICATION.md) covers formatting, independent
references and broader feature combinations.

```sh
cargo test --locked --features alloc --test real
cargo test --locked --test engineering --test interval_round --test interval_subdivision
cargo check --locked --lib --no-default-features --features serde
cargo test --locked --features serde --test rational_integrations
cargo test --locked --features alloc,serde --test rational_scale --test rational_width --test rational_destinations
cargo test --locked --features alloc,serde --test rational_text --test rational_integrations --test ordered --test enclosures
cargo test --locked --features alloc,serde --doc
```
