# numkit

numkit is a Rust library for fixed-point and floating-point decimal
arithmetic. It also supports binary floats, exact fractions, intervals, complex numbers,
dual numbers, elementary functions, and statistics.

**In development.** There are no releases yet. The API may change.
numkit uses the Rust 2024 edition and requires Rust 1.94 or later.

## Numerical guarantees

The [evidence matrix](docs/roadmap/evidence.md) separates checked Rust
kernels, mathematical models and tests by operation family. A model needs
a separate argument connecting it to the implementation. Agreement with
directed MPFR vectors establishes neither a worst-case error bound nor
universal correct rounding. See the [decNumber case review](docs/roadmap/stress.md).

`Context::exp` rounds half-even. Use [`exp_certified`](docs/math/certified-exp.md)
to round in the selected mode. The general π calculation starts with 16 guard
places and refines within the context's precision and storage capacity.
See [working storage](SUPPORT.md#working-storage) for resource limits and
handling `INSUFFICIENT_STORAGE`.

## Installation

Add the Git dependency to your `Cargo.toml`. Pin a revision if you need a
particular API. Check [compiler requirements and migration](docs/compatibility.md)
before changing revisions or exchanging stored data.

```toml
[dependencies]
numkit = { git = "https://github.com/ericlagergren/numkit" }
```

The default build uses only `core`. Enable `alloc` for heap-backed
operations on fixed-width and IEEE types without pulling in
arbitrary-precision dependencies. Enable `apd` for `Decimal` and `Context`,
`apr` for [`Rational`](SUPPORT.md#rational-arithmetic) and surds, `apb` for
[`binary::Float`](SUPPORT.md#binary-floating-point), `special`/`poly`/`solve`/`stats`
for higher numerical routines, and `real` for certified real enclosures.
The `std` feature includes `alloc`. Money, day counts, rates, annuities,
cash flows and bonds live in the companion `numkit-finance` crate.

## Guides

- [Choose a number type](docs/guides/README.md)
- [Split a bill in whole cents](docs/guides/allocation.md)
- [Choose where to round](docs/guides/rounding.md)
- [Set precision at runtime](docs/guides/precision.md)

## Explore the library

- [Run the examples](crates/numkit/examples/README.md) to reconcile an invoice, check
  Treasury prices or estimate clock drift from the included data.
- [Look up an operation](SUPPORT.md) or [choose Cargo features](SUPPORT.md#cargo-features)
  for Serde, JSON numbers, PostgreSQL and other integrations.
- [Enclose real expressions](docs/real/README.md) and refine bounds within a
  [working budget](docs/real/README.md#handle-an-unsuccessful-evaluation).
- [Handle tagged money, day counts, cash flows and bonds](crates/finance/README.md)
  with `numkit-finance`.
- [Check planar orientation and circle membership](crates/geometry/README.md)
  exactly for binary64 points with `numkit-geometry`.
- [Compare benchmarks](crates/comparison/README.md) by workload and type.
  In the mixed-scale sample, `rust_decimal` beat arbitrary-precision
  `Decimal` on addition and division. The fixed-scale results use a
  narrower contract.
- [Run the checks](VERIFICATION.md) or inspect the [proofs](proofs/README.md).
  The [roadmap](docs/roadmap/README.md)
  separates current capabilities from proposed work. The [testing plan](docs/roadmap/testing.md)
  tracks gaps in correctness checks and benchmarks.

From a checkout, build the full API reference and run the sample programs'
tests with the following commands.

```sh
cargo doc --locked --no-deps --all-features --open
cargo test --locked --all-features --examples
```

Licensed under [BSD-3-Clause](LICENSE). See also [LICENSE-Go](LICENSE-Go).
