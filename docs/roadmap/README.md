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

[Issue #435](https://github.com/ericlagergren/numkit/issues/435) tracks
the library and validated arithmetic in [`numkit-real`](../../crates/real/README.md).

**First milestone reached.** The [balance example](../../crates/real/examples/balance.rs)
certifies that 100 × exp(1/20) rounds half-even to **105.13**. At three
working digits the evaluator returns the last bounds and `Stop::Precision`.
The [decision tests](../../crates/real/tests/decision.rs) check both outcomes.

| Stage | Available now | Remaining work |
| --- | --- | --- |
| V1–V3 | [Measured sets](../../crates/real/tests/sets.rs), [adaptive evaluation](../../crates/real/tests/adaptive.rs) and certified rounding, signs and comparisons | Extend domain reporting as operations are added. Keep the [boundary tests](../../crates/real/tests/review_regressions.rs) passing. |
| V4 | [Direct decimal balls](../ball-arithmetic.md) for sums, differences, products, FMA, squares, quotients, reciprocals and square roots. [Geometry](../../crates/numkit/tests/ball_geometry.rs) covers containment, overlap, hulls and intersections. | Keep [compact radii](../ball-arithmetic.md#choosing-the-radius-precision) opt-in. Test other workloads before changing defaults. |
| V5–V7 | The point evaluator supports elementary functions. N5 and N6 document individual guarantees. [Complex boxes](../complex-boxes.md) cover arithmetic and modulus. | Share certified real kernels and add complex argument, branch-dependent functions and special functions. |
| V8–V11 | N7 provides scalar root isolation and range integration. | Add ball polynomials and series, root certification, validated integration and verified matrices. |
| V12 | [Exact and Arb reference cases](../../crates/real/EVIDENCE.md) for points and a reproducible cost report | Extend independent checks to uncertain inputs and each new operation. |

## Status by area

| Area | Available now | Proposed work |
| --- | --- | --- |
| [Rational arithmetic](ratios.md) | R1–R7 cover scale and width conversions, approximation, exact and simplest float input, directed binary output, fused arithmetic and mergeable reductions | Verify binary rounding against MPFR |
| [Decimal formats](decimal.md) | D1–D6 plus D7 extrema, `powr` and NaN payloads | Single-rounding narrowing arithmetic and scaled products |
| [Rust and external systems](ecosystem.md) | E1–E10 include rational traits, generators, Serde, archives, schemas, Arrow, DataFusion, Polars, MySQL, arrays, Python, C and decimal migration | Parquet round trips, additional checked traits, directed float output and shortest round-trip input |
| [Numerical guarantees](enclosures.md) | N1–N4 include extended intervals and balls. N5–N6 provide operation-specific bounds. N7 covers root isolation and integration with a range bound | Extend coverage as independent bounds and reference tests become available |
| [Algorithms](algorithms.md) | A1 growth and cash flows, A2 quantiles, regression, correlation, higher moments, skewness and excess kurtosis, A3 dual and complex functions including dual tangent and inverse trigonometry | Weighted statistics, more quantile conventions, complex branch handling and higher derivatives |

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
   [math families](enclosures.md#additional-math-packages). Leave Bessel,
   zeta, Airy and similar functions until a caller needs them.

The area pages link to the tests for each extension. Query engines,
archives and migration adapters live in standalone packages under
[`integrations/`](../../integrations).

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
cargo test --locked -p numkit-real
cargo test --locked --test engineering --test interval_round --test interval_subdivision
cargo check --locked --lib --no-default-features --features serde
cargo test --locked --features serde --test rational_integrations
cargo test --locked --features alloc,serde --test rational_scale --test rational_width --test rational_destinations
cargo test --locked --features alloc,serde --test rational_text --test rational_integrations --test ordered --test enclosures
cargo test --locked --features alloc,serde --doc
```
