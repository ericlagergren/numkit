#!/usr/bin/env bash
# Recompile just the numkit MPFR bridge and run named upstream programs.
# Keep the full suite results, its libraries and its trace files intact.
set -euo pipefail
ulimit -c 0
here=$(cd "$(dirname "$0")" && pwd)
root=$(realpath "${1:?GNU build directory}")
shift
: "${1:?one or more test names such as tasin tcos}"
out=$(mktemp -d "$root/recheck.XXXXXX")
echo "Results in $out"
cargo build --locked --release --manifest-path "$here/../../capi/Cargo.toml" \
    --target-dir "$root/recheck-target"
mkdir -p "$out/logs/events" "$out/mpfr/src" "$out/target/release"
cp "$root/recheck-target/release/libnumkit_capi.so" "$out/target/release/"
ln -s "$root/install" "$out/install"
ln -s "$root/mpfr/src/.libs" "$out/mpfr/src/.libs"
cp "$root/logs/mpfr-build" "$out/logs/"
python3 "$here/relink.py" mpfr "$out" "$out/target"
ln -s "$out"/numkit-libmpfr.so.* "$out/libmpfr.so.6"
cd "$root/mpfr/tests"
export srcdir="$root/mpfr-4.2.1/tests"
export NUMKIT_TEST_TRACE="$out/decimal.txt"
status=0
for name in "$@"; do
    [[ $name =~ ^[[:alnum:]_-]+$ && -x $name ]] || exit 2
    LD_PRELOAD="$out/libmpfr.so.6" ldd "./$name" > "$out/$name.link"
    grep -Fq "$out/libmpfr.so.6" "$out/$name.link"
    grep -q libnumkit_capi "$out/$name.link"
    export NUMKIT_EVENTS="$out/logs/events/mpfr_tests-$name"
    rc=0
    timeout -k 5 "${TEST_TIMEOUT:-300}" env LD_PRELOAD="$out/libmpfr.so.6" "./$name" > "$out/$name.log" 2>&1 || rc=$?
    printf '%s\t%s\n' "$name" "$rc" | tee -a "$out/tests.tsv"
    if ((rc)); then status=1; fi
done
exit "$status"
