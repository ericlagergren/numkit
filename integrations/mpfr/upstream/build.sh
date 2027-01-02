#!/usr/bin/env bash
# Private, instrumented link target. Never install this as system MPFR.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${1:?new prefix}"
prefix=$(realpath "$1")
cd "$here"
mkdir "$prefix/lib" "$prefix/include"
cp "${MPFR_INCLUDE:-/usr/include}/mpfr.h" "$prefix/include/"
cargo build --manifest-path ../../capi/Cargo.toml --target-dir "$prefix/target" --release --locked
lib="$prefix/target/release"
probe=()
extra=()
if [[ ${2:-} = combined ]]; then
    cc -std=gnu11 -O2 -Wall -Wextra -Werror -fPIC -c ../../gmp/entry.c -o "$prefix/entry.o"
    probe=(-finstrument-functions)
    extra=("$prefix/entry.o")
fi
export CPATH="$prefix/include${CPATH:+:$CPATH}"
cc "${probe[@]}" -std=gnu11 -O2 -g -Wall -Wextra -Werror -fPIC -I../../capi/include \
    -c adapter.c -o "$prefix/adapter.o"
python3 unsupported.py "$prefix/adapter.o" > "$prefix/unsupported.c"
cc "${probe[@]}" -std=gnu2x -O2 -g -fPIC -shared "$prefix/unsupported.c" "$prefix/adapter.o" \
    "${extra[@]}" -L"$lib" -Wl,-rpath,"$lib" -Wl,-z,defs,-soname,libnumkit_probe.so \
    -lnumkit_capi -lgmp -lm -o "$prefix/lib/libnumkit_probe.so"
ln -s libnumkit_probe.so "$prefix/lib/libmpfr.so"
