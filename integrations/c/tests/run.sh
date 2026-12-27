#!/bin/sh
# Native release check on Linux.
set -eu
cd "$(dirname "$0")/.."
# Both interfaces must be usable from a single translation unit.
if test -f ../capi/include/numkit.h; then
    "${CC:-cc}" -std=c11 -Wall -Wextra -Werror -pedantic -Iinclude \
        -include ../capi/include/numkit.h -fsyntax-only tests/caller.c
    "${CC:-cc}" -std=c11 -Wall -Wextra -Werror -pedantic -Iinclude \
        -include numkit_bid64.h -include ../capi/include/numkit.h -fsyntax-only tests/caller.c
fi
cargo build --locked --release
cbindgen --quiet --verify --config cbindgen.toml --output include/numkit_bid64.h
lib="$(cd "${CARGO_TARGET_DIR:-target}/release" && pwd)"
"${CC:-cc}" -std=c11 -Wall -Wextra -Werror -pedantic -Iinclude tests/caller.c \
    -L"$lib" -lnumkit_c -Wl,-rpath,"$lib" -o "$lib/caller"
"$lib/caller"
"${CC:-cc}" -std=c11 -Wall -Wextra -Werror -pedantic -Iinclude tests/caller.c \
    "$lib/libnumkit_c.a" -ldl -lpthread -lm -o "$lib/caller_static"
"$lib/caller_static"
