#!/usr/bin/env bash
# Run both upstream suites from pristine release tarballs, preserving controls.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
archives=$(realpath "${1:?directory containing both GNU release tarballs}")
mkdir "${2:?new build directory}"
root=$(realpath "$2")
mkdir "$root"/{install,logs,native}
(
    cd "$archives"
    sha256sum --check <<'SUMS'
a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898  gmp-6.3.0.tar.xz
277807353a6726978996945af13e52829e3abd7a9a5b7fb2793894e18f1fcbb2  mpfr-4.2.1.tar.xz
SUMS
)
status=0
for release in gmp-6.3.0 mpfr-4.2.1; do
    pkg=${release%%-*}
    crate=$pkg
    if [[ $pkg = mpfr ]]; then crate=capi; fi
    cargo build --locked --release --manifest-path "$here/../../$crate/Cargo.toml" \
        --target-dir "$root/target"
    tar -xf "$archives/$release.tar.xz" -C "$root"
    mkdir "$root/$pkg"
    cd "$root/$pkg"
    "../$release/configure" --prefix="$root/install" --disable-static --enable-shared \
        > "../logs/$pkg-configure" 2>&1
    make -j"${JOBS:-3}" > "../logs/$pkg-build" 2>&1
    make install > "../logs/$pkg-install" 2>&1
    make -k -j"${JOBS:-3}" check > "../logs/$pkg-ref" 2>&1 || status=1
    python3 "$here/relink.py" "$pkg" "$root" "$root/target"
    "$here/check.sh" "$root" "$pkg" || status=1
done
# The private consumer prefix contains the rebuilt MPFR and stock GMP
# stays on the system search path. Keep the two experiments independent.
mkdir "$root/native"/{lib,include}
cp "$root/install/include/mpfr.h" "$root/native/include/"
cp "$root"/numkit-libmpfr.so.* "$root/native/lib/libmpfr.so.6"
ln -s libmpfr.so.6 "$root/native/lib/libmpfr.so"
python3 "$here/results.py" "$root"
exit "$status"
