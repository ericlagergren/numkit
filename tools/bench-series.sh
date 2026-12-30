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
if grep -q '^ln ' tools/series-cases.txt; then
    # Compare to the burst exponential while #1298 is a separate PR.
    # A checkout lacking that object can supply another revision.
    exp=${EXP_REV:-1c44808dd7f3dc2ca6cfb22b44afa171abac9fda}
    if git cat-file -e "$exp^{commit}" 2>/dev/null; then
        echo "Newton exp revision: $(git rev-parse "$exp")"
        build_series "$exp" inversion
    else
        echo "Newton uses the candidate exponential at $2"
        ln -s head "$scratch/inversion"
    fi
fi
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
        have_head=0
        if measure head "$op" "$p" "$operand"; then
            have_head=1
            if (( have_base )); then cmp "$scratch/base.out" "$scratch/head.out"; fi
        fi
        if [[ "$op" == ln ]] && measure inversion newton "$p" "$operand" && (( have_head )); then
            cmp "$scratch/inversion.out" "$scratch/head.out"
        fi
    done < tools/series-cases.txt
done
