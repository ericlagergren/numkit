#!/usr/bin/env bash
# Build all sources and run every test, even if an earlier test failed.
set -euo pipefail
ulimit -c 0
here=$(cd "$(dirname "$0")" && pwd)
package=${1:?mpc, mpfi or flint}
backend=${2:?reference or numkit}
mkdir "${3:?new build directory}"
work=$(realpath "$3")
out=$work/results
mkdir "$out" "$work/src"
cd "$work"
export LC_ALL=C
case $package in
    mpc|mpfi)
        source_package=mpclib3
        if [[ $package = mpfi ]]; then source_package=mpfi; fi
        apt-get source --download-only --only-source "$source_package"
        archive=$(echo "$source_package"_*.orig.tar.*)
        sha256sum "$archive"
        tar -xf "$archive" --strip-components=1 -C src
        ;;
    flint)
        curl -fsSL --retry 3 https://codeload.github.com/flintlib/flint/tar.gz/e143df4b0f19d2f841e36234a12b69f48c4359b9 -o flint.tar.gz
        tar -xf flint.tar.gz --strip-components=1 -C src
        ;;
    *) exit 2 ;;
esac

prefix=/usr
if [[ $backend = numkit ]]; then
    prefix=$work/prefix
    "$here/build.sh" "$prefix"
    export LD_LIBRARY_PATH="$prefix/lib"
elif [[ $backend != reference ]]; then
    exit 2
fi

cd src
log() {
    local path=$out/$1.log
    shift
    if ! "$@" > "$path" 2>&1; then
        tail -60 "$path"
        exit 1
    fi
}
jobs=${JOBS:-4}
if [[ $package = flint ]]; then
    log configure ./configure --with-gmp=/usr --with-mpfr="$prefix" --disable-static --disable-dependency-tracking
    export LD_LIBRARY_PATH="$PWD:${LD_LIBRARY_PATH:-}"
else
    if [[ ! -x configure ]]; then log autoreconf autoreconf -fi; fi
    log configure ./configure --disable-static --with-mpfr="$prefix"
fi
log build make -j"$jobs"
library=$(find . -name "lib$package.so" -print -quit)
test -n "$library"
ldd "$library" | tee "$out/dependencies.txt"
if [[ $backend = numkit ]]; then
    grep -q libnumkit_capi "$out/dependencies.txt"
    if grep -q 'libmpfr\.' "$out/dependencies.txt"; then exit 1; fi
else
    grep -q 'libmpfr\.' "$out/dependencies.txt"
fi
nm -Du "$library" | awk '$NF ~ /mpfr/ {print $NF}' | sort -u | tee "$out/imports.txt"
if [[ $backend = numkit ]]; then
    export NUMKIT_TEST_TRACE="$out/arithmetic.txt"
    touch "$NUMKIT_TEST_TRACE"
fi
rc=0
if [[ $package = flint ]]; then
    log tests make -j"$jobs" tests
    python3 "$here/flint.py" "$out" "$jobs" || rc=$?
else
    make -k -j"$jobs" check LOG_COMPILER="timeout -k 5 ${TEST_TIMEOUT:-90}" > "$out/check.log" 2>&1 || rc=$?
    grep -E '^(FAIL|ERROR|SKIP|XPASS|XFAIL):|^# (TOTAL|PASS|SKIP|XFAIL|FAIL|XPASS|ERROR):' "$out/check.log" || true
    shopt -s nullglob
    files=(tests/*.trs tests/*.log)
    if ((${#files[@]})); then cp "${files[@]}" "$out/"; fi
    grep -h '^NUMKIT_UNSUPPORTED ' tests/t*.log --exclude=test-suite.log | sort | uniq -c || true
    grep -h '^:test-result:' tests/*.trs | sort | uniq -c || true
    for f in tests/*.trs; do
        if grep -q '^:test-result: FAIL' "$f"; then
            echo "---- $f"
            head -c 500 "${f%.trs}.log"
            echo
        fi
    done
    if ((rc)); then tail -30 "$out/check.log"; fi
fi
if [[ $backend = numkit ]]; then python3 "$here/audit.py" "$out"; fi
exit "$rc"
