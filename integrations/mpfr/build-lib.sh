#!/bin/sh
# Build only the private MPFR adapter and its numkit dependency.
set -eu
here=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
mkdir "${1:?new build directory}"
build=$(realpath "$1")
lib="$build/target/release"
cd "$here"
cargo build --target-dir "$build/target" --locked --release --manifest-path ../capi/Cargo.toml
cc -std=c11 -fPIC -O2 -g -Wall -Wextra -Werror -shared number.c format.c \
    -I../capi/include -L"$lib" -Wl,-rpath,"$lib" -Wl,-z,defs \
    -Wl,-soname,libnumkit_mpfr.so -lnumkit_capi -lgmp -lm -o "$build/libnumkit_mpfr.so"
