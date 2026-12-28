#!/bin/sh
# Build and test both configurations in a disposable directory.
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
curl -fsSL --retry 3 https://deb.debian.org/debian/pool/main/g/gawk/gawk_5.3.2.orig.tar.xz -o "$work/gawk.tar.xz"
echo "3b2a95bc6de68e2dc833ce547e366d62001274f8b892c6424f34f70d321cda70  $work/gawk.tar.xz" | sha256sum -c -
tar -xf "$work/gawk.tar.xz" -C "$work"
src="$work/gawk-5.3.2"
mkdir "$work/reference"
(
    cd "$work/reference"
    "$src/configure" --disable-nls
    make -j4 -C support
    make -j4 gawk
    make -j4 -C extension intdiv.la
)
./build.sh "$src" "$work/numkit"
python3 compare.py "$work/reference" "$work/numkit"
