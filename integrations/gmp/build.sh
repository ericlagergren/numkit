#!/usr/bin/env bash
# Add to the MPFR test prefix. Headers, allocation and other symbols
# remain with the original GMP. No process-wide symbol interposition.
set -euo pipefail
prefix=$(realpath "${1:?MPFR probe prefix}")
cd "$(dirname "$0")"
cargo build --target-dir "$prefix/target" --release --locked
lib="$prefix/target/release"
for origin in flint driver; do
    visibility=default
    if [[ $origin = flint ]]; then visibility=hidden; fi
    cc -std=gnu11 -O2 -g -Wall -Wextra -Werror -fPIC -fvisibility="$visibility" \
        -DORIGIN="\"$origin\"" -c wrap.c -o "$prefix/$origin.o"
done
nm -g --defined-only "$prefix/flint.o" | awk '$3 ~ /^__wrap_/ {print substr($3, 8)}' \
    | sort > "$prefix/wrapped.txt"
test -s "$prefix/wrapped.txt"
flags=$(sed 's/^/-Wl,--wrap=/' "$prefix/wrapped.txt" | paste -sd ' ')
# FLINT 2.9 exports LIBS to all test submakes and links libflint with LIBS2.
cat > "$prefix/gmp.mk" <<MAKE
LIBS2 += $flags $prefix/flint.o -L$lib -Wl,-rpath,$lib -lnumkit_gmp -lgmp
LIBS += $flags $prefix/driver.o -L$lib -Wl,-rpath,$lib -lnumkit_gmp -lgmp
MAKE

cc -O2 -Wall -Wextra -Werror check.c -lgmp -o "$prefix/reference"
# Each argument is a linker option generated from one wrapper symbol.
mapfile -t wrappers < <(sed 's/^/-Wl,--wrap=/' "$prefix/wrapped.txt")
cc -O2 -Wall -Wextra -Werror -DCHECK_FLINT_PADDING check.c "${wrappers[@]}" "$prefix/driver.o" \
    -L"$lib" -Wl,-rpath,"$lib" -lnumkit_gmp -lgmp -o "$prefix/check"
"$prefix/reference" > "$prefix/reference.txt"
"$prefix/check" > "$prefix/check.txt"
cmp "$prefix/reference.txt" "$prefix/check.txt"
echo "GMP differential checks passed"
