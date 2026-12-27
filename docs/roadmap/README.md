# Development roadmap

Use the [API reference](../../SUPPORT.md) for current behavior. These
notes track the work that grew out of the [original milestone](https://github.com/ericlagergren/numkit/commit/ac33ae7306ca43b14deb5630568621dd5c1bf45b).
Names under **Proposed** are design sketches. They can change before
implementation.

Two examples motivate the work. A fraction just above 1.245 should round
to 1.25 in cents, even when an intermediate decimal would lose the small
excess. An interval that crosses a rounding boundary should tell the
caller that the answer is still uncertain.

## Current roadmap

[Issue #435](https://github.com/ericlagergren/numkit/issues/435) tracks
remaining library work and the validated arithmetic plan for
[`numkit-real`](../../crates/real/README.md). Its first milestone is to
certify that 100 × exp(1/20) rounds half-even to 105.13, return the
deciding interval and report an exhausted budget explicitly.

- V1–V3 define input sets, adaptive evaluation and certified decisions.
  V12 starts alongside them with reproducible reference cases.
- V4–V7 build real balls, elementary functions, complex balls and
  special functions on those contracts.
- V8–V11 cover polynomials and series, root certification, integration
  and verified matrices.

Use the issue for acceptance tests and completion evidence. The area
pages below give the earlier milestone history and individual API limits.

## Status by area

| Area | Available now | Proposed work |
| --- | --- | --- |
| [Rational arithmetic](ratios.md) | R1–R7 cover scale and width conversions, approximation, exact and simplest float input, directed binary output, fused arithmetic and mergeable reductions | Verify binary rounding against MPFR |
| [Decimal formats](decimal.md) | D1–D6 cover engineering notation, native power and logarithm flags, increments, product division, streaming and directed ties | D7 includes narrowing arithmetic, extrema, `powr`, scaled products and NaN payloads |
| [Rust and external systems](ecosystem.md) | E1–E4 include Serde, recurring text, literals and ordered keys. E5–E7 include Arrow, MySQL, arrays and Python. E9 covers binary floats | Additional E3 traits, E5 query engines, E6 archives and schemas, E8 trait coverage and E9 conversions |
| [Numerical guarantees](enclosures.md) | N1–N4 include extended intervals and balls. N5–N6 provide operation-specific bounds. N7 covers root isolation and integration with a range bound | Extend coverage as independent bounds and reference tests become available |
| [Algorithms](algorithms.md) | A1 compound growth and cash flows, A2 quantiles, correlation and linear regression, basic `Dual` and `Complex` functions | A2 higher moments, A3 additional pair functions |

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

E5–E7 run alongside these milestones. Use the pull requests below
to check the review and merge status of individual extensions.

- A2 builds on exact accumulators for [correlation](https://github.com/ericlagergren/numkit/pull/409),
  [higher moments](https://github.com/ericlagergren/numkit/pull/430)
  and [skewness and kurtosis](https://github.com/ericlagergren/numkit/pull/437).
- A3 adds [dual tangent and inverse trigonometric functions](https://github.com/ericlagergren/numkit/pull/450).
- D7 adds [NaN payloads](https://github.com/ericlagergren/numkit/pull/446),
  [extrema](https://github.com/ericlagergren/numkit/pull/447)
  and [`powr`](https://github.com/ericlagergren/numkit/pull/448).
- E3 extends [rational arithmetic traits](https://github.com/ericlagergren/numkit/pull/449).
- E5 and E6 cover query engines, archives and schemas in the
  [integration plan](ecosystem.md#e5--databases-and-columns).
- E8 covers [word widening](https://github.com/ericlagergren/numkit/pull/434),
  Serde for [composites](https://github.com/ericlagergren/numkit/pull/436)
  and [contexts](https://github.com/ericlagergren/numkit/pull/438),
  [complex text](https://github.com/ericlagergren/numkit/pull/441),
  [rational generators](https://github.com/ericlagergren/numkit/pull/442)
  and [composite generators](https://github.com/ericlagergren/numkit/pull/444).
- E9 adds [decimal migration adapters](https://github.com/ericlagergren/numkit/pull/443).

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

MySQL and Arrow work can proceed independently. Build higher-level query
integrations on tested arrays. Keep optional dependencies out of core
builds and check previously written bytes when a binary format changes.

## Regression checks

Run from the repository root. The individual pages link to focused
tests. [Verification](../../VERIFICATION.md) covers formatting, independent
references and broader feature combinations.

```sh
cargo test --locked --test engineering --test interval_round --test interval_subdivision
cargo check --locked --lib --no-default-features --features serde
cargo test --locked --features serde --test rational_integrations
cargo test --locked --features alloc,serde --test rational_scale --test rational_width --test rational_destinations
cargo test --locked --features alloc,serde --test rational_text --test rational_integrations --test ordered --test enclosures
cargo test --locked --features alloc,serde --doc
```
