#!/usr/bin/env bash
# Compare two checkouts on identical inputs, including every retry.
set -euo pipefail
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
build_series() {
    local revision=$1 dir="$scratch/$2"
    local -a deps=()
    mkdir "$dir"
    git archive "$revision" | tar xf - -C "$dir"
    (cd "$dir" && cargo build --locked --release --features alloc --lib)
    while read -r path; do
        deps+=("-Ldependency=$path")
    done < <(find "$dir/target/release" -type f \( -name '*.rlib' -o -name 'libruint_macro-*.so' -o -name 'libruint_macro-*.dylib' \) -exec dirname {} \; | sort -u)
    rustc --edition 2024 -O tools/bench_series.rs "${deps[@]}" \
        --extern numkit="$dir/target/release/libnumkit.rlib" -o "$dir/bench"
}
unset CARGO_TARGET_DIR CARGO_BUILD_BUILD_DIR
build_series "$1" base
build_series "$2" head
measure() {
    local method=$1
    shift
    printf '%s,' "$method" >&2
    timeout "${TIMEOUT:-60}" "$scratch/$method/bench" "$@" > "$scratch/$method.out" || {
        local status=$?
        if [[ $status == 124 ]]; then
            echo "timed out $* after ${TIMEOUT:-60}s" >&2
            return 124
        fi
        exit "$status"
    }
}
echo 'revision,function,precision,input,ns' >&2
for p in ${PRECISIONS:-10000 100000 1000000}; do
    while read -r op operand; do
        have_base=0
        if measure base "$op" "$p" "$operand"; then have_base=1; fi
        if measure head "$op" "$p" "$operand" && (( have_base )); then
            cmp "$scratch/base.out" "$scratch/head.out"
        fi
    done < tools/series-cases.txt
done
