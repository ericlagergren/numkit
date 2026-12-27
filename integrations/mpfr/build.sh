#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
src=$(realpath "${1:?path to GNU awk 5.3.2 source}")
mkdir "${2:?separate build directory}"
build=$(realpath "$2")
lib="$build/target/release"
cd "$here"
cargo build --target-dir "$build/target" --locked --release --manifest-path ../capi/Cargo.toml
cc -std=c11 -fPIC -O2 -g -Wall -Wextra -Werror -shared number.c format.c \
    -I../capi/include -L"$lib" -Wl,-rpath,"$lib" -Wl,-z,defs \
    -Wl,-soname,libnumkit_gawk.so -lnumkit_capi -lgmp -lm -o "$build/libnumkit_gawk.so"
cd "$build"
# Only the private build tree resolves configure's -lmpfr to this adapter.
ln -s libnumkit_gawk.so libmpfr.so
CPPFLAGS="-I$here -I$here/../capi/include" LDFLAGS="-L$build -Wl,-rpath,$build" \
    "$src/configure" --disable-nls
grep -q '^#define HAVE_MPFR 1' config.h
make -j4 -C support
make -j4 gawk
make -j4 -C extension intdiv.la
./gawk --version
ldd ./gawk extension/.libs/intdiv.so > dependencies.txt
cat dependencies.txt
grep -q libnumkit_capi dependencies.txt
if grep -q 'libmpfr\.' dependencies.txt; then exit 1; fi
