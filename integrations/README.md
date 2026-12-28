# Integrations

These packages connect numkit to other libraries, databases, languages and
file formats. All except [`mpfr`](mpfr/README.md) are members of the
[workspace](../Cargo.toml) and share its lockfile and lints. `mpfr` holds C
sources that build against [`capi`](capi/README.md).

## Feature or package

- **Add a Cargo feature to `numkit`** when the integration implements a
  trait from another library directly on numkit types. Rust requires those
  implementations to live in `numkit`. `serde`, `num-traits` and the
  PostgreSQL drivers work this way.
- **Add a package here** when the integration defines its own types,
  functions or bindings. Its dependencies then stay out of `numkit`. The
  [MySQL adapter](mysql/README.md) needs a wrapper to carry the column's
  precision, so it is a package.

## Add a package

1. Create `integrations/<name>` with the package name `numkit-<name>`. The
   workspace includes it automatically. Inherit `edition`, `license`,
   `rust-version` and `lints`. Cargo cannot extend inherited lints. Put
   stricter ones in the source, such as `#![forbid(unsafe_code)]`.
2. Depend on `numkit` with `default-features = false` and only the features
   that the package needs.
3. Add the name and its feature sets to the
   [test matrix](../.github/workflows/integrations.yml). Use a separate
   workflow only for packages that need other toolchains or services.

## Test

Select one package at a time. A build of the whole workspace enables
`alloc` and `std` in `numkit` for every adapter, which can hide a missing
feature or a broken `no_std` build.

```sh
cargo test --locked -p numkit-arrow
tools/lint.sh --integrations
```

The packages share the `target` directory at the repository root.
