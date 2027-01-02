#!/usr/bin/env bash
# Run from the workspace root. rust-lint.txt pins the toolchain, since each
# release changes the lints. It needs clippy and the wasm32-unknown-unknown target.
# --subset lints a few representative feature sets, as pull requests do.
# --integrations lints only the packages under integrations/.
set -euo pipefail

subset=false
integrations=false
case "$*" in
  "") ;;
  --subset) subset=true ;;
  --integrations) integrations=true ;;
  *) echo "usage: $0 [--subset | --integrations]" >&2; exit 2 ;;
esac

export CARGO_BUILD_WARNINGS=deny
export CARGO_TERM_COLOR=never
toolchain=$(cat rust-lint.txt)
log=$(mktemp)
trap 'rm -f "$log"' EXIT

# Some Cargo diagnostics, including unused manifest keys, still exit
# successfully even with build.warnings=deny. Check their headers too.
lint() {
  cargo "+$toolchain" clippy --locked "$@" -- -D warnings 2>&1 | tee "$log"
  if grep -Eq '^warning(:|\[)' "$log"; then
    echo "Unexpected warning from cargo clippy $*" >&2
    exit 1
  fi
}

if "$integrations"; then
  # The live feature of numkit-mysql links the native MySQL client.
  lint --workspace --exclude numkit --exclude numkit-comparison --exclude numkit-finance --exclude numkit-geometry \
    --exclude numkit-mysql --all-features --all-targets
  lint -p numkit-mysql --features diesel,sqlx --all-targets
  exit
fi

lint -p numkit -p numkit-comparison -p numkit-finance -p numkit-geometry --all-features --all-targets
lint -p numkit-finance --no-default-features --all-targets
client=(--manifest-path tools/noalloc/Cargo.toml --release)

if "$subset"; then
  for features in "" alloc apd std,serde,num-traits; do
    lint -p numkit --all-targets --no-default-features --features "$features"
  done
  lint "${client[@]}" --target wasm32-unknown-unknown
  exit
fi

# The comparison package enables apd through feature unification.
# Build the library separately to check each combination on its own.
for features in "" alloc std serde alloc,serde std,serde; do
  for tables in "" large-dpd-tables; do
    flags="$features"
    if [[ -n "$tables" ]]; then
      flags="${flags:+$flags,}$tables"
    fi
    lint -p numkit --all-targets --no-default-features --features "$flags"
    lint -p numkit --all-targets --no-default-features --features "${flags:+$flags,}num-traits"
  done
done

# Each integration and domain feature also has to build without the others.
for feature in arbitrary bytemuck ctutils diesel postgres-types proptest rand serde_json sqlx zeroize apd apr apb special poly solve stats real; do
  lint -p numkit --all-targets --no-default-features --features "$feature"
done

lint "${client[@]}" --target wasm32-unknown-unknown
lint "${client[@]}" --target wasm32-unknown-unknown --features serde
lint "${client[@]}" --features count
