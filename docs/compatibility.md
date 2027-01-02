# Choosing and updating a revision

numkit is in development. The [library manifest](../crates/numkit/Cargo.toml)
declares version 0.1.0 and disables publication. Different Git revisions
can carry the same version and differ in API, numerical behavior or bytes.
Use the same full Git `rev` for related packages, commit the application's
`Cargo.lock` and build with `--locked`. When using a checkout, keep all
path dependencies in the same revision. Two copies of numkit can define
incompatible Rust types with the same names.

## Current compiler requirements

The [workspace](../Cargo.toml) uses edition 2024 and declares Rust 1.94
as the minimum supported Rust version (MSRV). The Rust adapters below
share the workspace lockfile. They also declare 1.94
except [DataFusion](../integrations/datafusion/Cargo.toml) and
[Polars](../integrations/polars/Cargo.toml), which declare 1.95.
The [integration workflow](../.github/workflows/integrations.yml) uses
1.95.0 for DataFusion. The Polars job uses a newer compiler,
so a green run there alone does not establish the declared minimum.

The [Rust workflow](../.github/workflows/ci.yml) checks a subset on
pull requests, with a wider locked feature matrix on main and manual
runs. Compiler pins for formatting and linting serve the development
tools. Native libraries, database servers, target support and the
versions selected by another application's resolver can impose additional
requirements. Check the actual dependency graph with `cargo tree -e features`.

## What to check on upgrade

Use the linked package documentation for supported operations at this
revision. These are separate compatibility questions. A successful build
can still change a rounding flag or the interpretation of a stored value.

| Package or module | API and result checks | Stored or exchanged data |
| --- | --- | --- |
| [numkit](../SUPPORT.md) | Check enabled types, literals and traits. For exact or rounded operations compare the value, quantum, zero sign, flags and errors as applicable. For approximations use the documented accuracy and domain. | Retain the width and encoding for raw words. Follow the [Serde field contracts](../SUPPORT.md#serde-representation). |
| [numkit::real](real/README.md) | Experimental. Check inclusion and the requested width or accuracy, domain coverage and refusal at limits. Enclosures may refine differently. | Keep the inputs, radix, requested precision and any evaluator step budgets for replay. Treat internal expression trees as implementation details. |
| [numkit-finance](../crates/finance/README.md) | Check currency tags, day counts, compounding, cash flows, bond pricing and rounding flags. Enable `apd` for `Decimal`-based routines. | Retain the currency tag, scale, date convention and rounding mode. |
| [numkit-geometry](../crates/geometry/README.md) | Check orientation, incircle signs and degenerate cases for finite binary64 input. | Retain the coordinate bits and point order for replay. |
| [numkit-comparison](../crates/comparison/README.md) | An unpublished benchmark package. Retain machine, build, workload and metric definitions to compare results. | Keep the report and revision together. |

For adapters, pin the driver or engine and its features with the adapter.
Rebuild importers and run the relevant package's own tests. In particular,
database protocols can lose information before an adapter reads a value.

| Adapter | API, result and interchange checks |
| --- | --- |
| [numkit-archives](../integrations/archives/README.md) | Preserve Borsh or rkyv framing and schema. Readers require byte-for-byte re-encoding of the numeric payload. |
| [numkit-arrays](../integrations/arrays/README.md) | Match enabled array libraries and dimensions. Check values and failures by logical index. Store shape and element encoding separately. |
| [numkit-arrow](../integrations/arrow/README.md) | Check precision, signed scale, validity and row errors. Retain Arrow and Parquet physical types and schema. |
| [numkit-avro](../integrations/avro/README.md) | Match precision and scale in the schema to the signed big-endian coefficient. |
| [numkit-bson](../integrations/bson/README.md) | Compare the full BID128 word. BSON Decimal128 writes it little-endian. |
| [numkit-capi](../integrations/capi/ABI.md) | Rebuild callers with the matching header and library. Unchanged symbol names can hide ABI changes. Verify codes, signatures and ownership. |
| [numkit-clickhouse](../integrations/clickhouse/README.md) | Match precision, scale and nullability. RowBinary carries the little-endian coefficient but omits the scale. |
| [numkit-datafusion](../integrations/datafusion/README.md) | Check UDF registration, rounding, nulls and output Arrow metadata against the selected engine. |
| [numkit-defmt](../integrations/defmt/README.md) | Pair firmware with matching decoder metadata. Verify logged values and conditions. |
| [numkit-duckdb](../integrations/duckdb/README.md) | Check native DECIMAL width, scale, exact conversion and NULL handling. |
| [numkit-migrate](../integrations/migrate/README.md) | Compare the components and representability limits of each enabled external type. |
| [numkit-mysql](../integrations/mysql/README.md) | Check driver features and DECIMAL precision and scale. Test exact rescaling and decimal text on both sides. |
| [numkit-oracle](../integrations/oracle/README.md) | Check NUMBER precision and signed scale. Keep the explicit SQL cast for text binds. |
| [numkit-polars](../integrations/polars/README.md) | Verify expression results, nulls and output decimal metadata with the selected Polars version. |
| [numkit-protobuf](../integrations/protobuf/README.md) | Preserve the google.type.Decimal string field. Check exact and explicitly rounded reads separately. |
| [numkit-py](../integrations/python/README.md) | Rebuild the matching extension. Compare Python Decimal and Fraction conversions, context behavior and exceptions. |
| [numkit-rayon](../integrations/rayon/README.md) | Compare serial finalization, flags and failures across worker counts. Keep the inputs for replay. |
| [numkit-schemars](../integrations/schemars/README.md) | Regenerate input and output schemas for quoted numeric strings. Validate representability with the decoder. |
| [numkit-sqlite](../integrations/sqlite/README.md) | Match driver features and TEXT affinity. Numeric affinity can turn exact text into a binary float. |
| [numkit-tiberius](../integrations/tiberius/README.md) | Match SQL Server precision and scale. Recheck the scale-38 parameter path and explicit casts. |
| [numkit-wasm](../integrations/wasm/README.md) | Match the wasm-bindgen generator to the crate. Test the generated JavaScript and Wasm together, including returned strings and status. |

## Downstream regression check

The [consumer](../tools/downstream/Cargo.toml) uses the checkout through
renamed path dependencies and an independent lockfile. Run from the
repository root with Python 3 and the desired Rust toolchain installed.

```sh
rustup run 1.94.0 python3 tools/downstream/check.py
rustup run stable python3 tools/downstream/check.py
```

For each row the [driver](../tools/downstream/check.py) verifies that
Cargo resolves one copy of numkit with precisely the listed features,
and that `num-bigint` and `num-integer` are absent whenever neither `apd`
nor `apr` is active. Then it runs the [public API tests](../tools/downstream/tests/consumer.rs).
The `real` case uses a [test fixture](../tools/downstream/bounds/Cargo.toml)
that re-exports `numkit::real::Real`. Its dependency enables `real`
and defaults even when the consumer disables both on its direct path.
The consumer tests `serde`, `num-traits` and `large-dpd-tables` separately
and together as `wire`. Every row checks redundant DPD encodings. The
`apd,serde` row also checks Decimal Postcard bytes for signed zero,
trailing zeros and a diagnostic payload without enabling numkit's `std`.

The `json` row enables [JSON numbers](../SUPPORT.md#json-numbers) through
numkit. The consumer disables the default features of Serde and
serde_json. The driver checks that `serde`, `serde_core` and `serde_json`
all keep `std` disabled in this row. Tests check fixed-scale failures
and, when `apd` or `real` is also enabled, compare quoted and unquoted
decimal text and distinguish direct input from a buffered float. With
the locked serde_json 1.0.157, reading `0.10000000000000000001` through
`Value` can deliver the text `0.1` to the adapter. Use the original JSON
bytes to retain every digit.

| Consumer selection | Active numkit features |
| --- | --- |
| No defaults | None |
| Consumer defaults | `default` (empty) |
| Only `large-dpd-tables` | `large-dpd-tables` |
| Only `num-traits` | `num-traits` |
| Only `serde` | `serde` |
| Only `wire` | The three wire features |
| Only `alloc` | `alloc` |
| `alloc,serde` without defaults | `alloc`, `serde` |
| Only `json` | `alloc`, `serde`, `serde_json` |
| Only `std` | `std`, `alloc` |
| Only `apd` | `alloc`, `apd` |
| `apd,serde` without defaults | `alloc`, `apd`, `serde` |
| `apd,json` without defaults | `alloc`, `apd`, `serde`, `serde_json` |
| Only `real` | `alloc`, `apb`, `apd`, `apr`, `default`, `real`, `special`, `stats` |
| All consumer features | `default`, `std`, `alloc`, `apb`, `apd`, `apr`, `real`, `special`, `stats`, `serde_json` and the three wire features |

The host harness uses the standard library. The separate
[allocator-free link](../tools/noalloc/Cargo.toml) exercises embedded
feature boundaries. The downstream check samples public behavior.
Use the [full verification instructions](../VERIFICATION.md) for the
library and adapter suites.

### PostgreSQL consumers

The [PostgreSQL client](../tools/interop/Cargo.toml) has an independent
lockfile. Run `rustup run 1.94.0 python3 tools/interop/check.py` or
`rustup run stable python3 tools/interop/check.py` from the repository root.
Each [test](../tools/interop/tests/minimal.rs) enables one of
`postgres-types`, `diesel` and `sqlx` with default features disabled.
The driver must resolve one copy of numkit with just its own feature,
`std` and `alloc`. The host graph excludes the other drivers, libpq,
Tokio and the synchronous and asynchronous PostgreSQL clients.

The tests check binary NUMERIC parameters for postgres-types and SQLx
and a bound Diesel query using the PostgreSQL backend. They require
no server. The [live client](../tools/interop/src/main.rs) still enables
all three drivers by default. Its existing run command needs libpq
and a PostgreSQL server specified by `DATABASE_URL`.

## Proposed SemVer policy for a first release

This proposal is for review. There is no released compatibility window yet.
Under this policy each published package would signal incompatible changes
with a minor version increase in a 0.y series where y is positive (for
example 0.1 → 0.2). From 1.0 onward, use major versions for breaking changes,
minor versions for backward-compatible additions and patches for compatible
fixes. Call out changes to numerical results or validation, even for a
correction restoring documented behavior.

| Package class | Examples requiring a breaking release under this proposal |
| --- | --- |
| All public libraries | Remove or incompatibly change a public call, required trait, feature or default capability. Raise the MSRV. |
| numkit | Change a promised result, rounding or trap rule, status bit, accepted input or persistent encoding. |
| Experimental and validated libraries | Narrow a guaranteed domain, weaken a bound or change the meaning of a successful result. Refining an interval within its contract is compatible. For [numkit-geometry](../crates/geometry/README.md), include predicate signs and degenerate cases. |
| Rust adapters | Break driver types in the public API, change a schema or null mapping, or drop support for previously valid bytes. |
| Language bindings | Change C calling conventions, ownership, layout or exported codes, or break a Python or JavaScript signature, result type or exception contract. |

Keep internal tools and benchmark reports tied to a source revision.
For each proposed MSRV increase, announce the old and new compiler versions,
affected packages, rationale and last compatible revision in the package
README and release notes before the change. Update the affected manifests
and check the new floor with the locked graph. Include replacement calls,
feature changes and data migration instructions in the breaking release notes.

### Upgrade review

1. Compare the old and new revisions with the same consumer, compiler,
   target and features. Record changes to public names, signatures, feature
   defaults and minimum compilers. Supply replacement calls for removed APIs.
2. For a numerical change, retain the original input, rounding and context,
   old and new outputs and an independent reference. Explain corrections,
   changed limits and new errors before updating expected results.
3. Read old messages with the new reader. Where rolling upgrades require
   it, test new messages with the old reader too. Include malformed inputs.
   Keep [settings](../crates/numkit/tests/settings_serde.rs),
   [rational](../crates/numkit/tests/rational_integrations.rs) and
   [composite](../crates/numkit/tests/composite_serde.rs) fixtures by
   representation. Distinguish the outer serializer's framing from
   numkit's bytes.
4. If stored data needs conversion, retain an old reader and an untouched
   copy. Decode with the original schema, convert exactly or choose an
   explicit rounding policy, then verify the new encoding before switching
   writers. Document how to read both formats during the transition.
