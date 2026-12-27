#!/usr/bin/env bash
# Use after stock make check, in a private build directory only.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export BUILD_ROOT=$(realpath "$1")
pkg=$2
cd "$BUILD_ROOT/$pkg"
case "$pkg" in
    mpfr) lib=src/.libs/libmpfr.so ;;
    gmp) lib=.libs/libgmp.so ;;
    *) exit 2 ;;
esac
library=$(realpath "$lib")
cmp "$library" "$BUILD_ROOT/stock-${library##*/}"
mkdir -p ../logs/events
cp "$BUILD_ROOT/numkit-${library##*/}" "$library"
ldd "$library" | tee "../logs/$pkg-link.txt"
grep -q libnumkit "../logs/$pkg-link.txt"
rc=0
make -k -j"${JOBS:-3}" check LOG_COMPILER="$here/runner.sh" > "../logs/$pkg-check" 2>&1 || rc=$?
grep -E '^# (TOTAL|PASS|FAIL|SKIP|ERROR):|^FAIL:|^ERROR:' "../logs/$pkg-check" || true
exit "$rc"
