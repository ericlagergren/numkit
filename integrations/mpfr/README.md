# A private MPFR source adapter for numkit

Build the shared library separately on LP64 Linux with a C11 compiler,
GMP development headers and Rust. Start in `integrations/mpfr`.

```sh
work=$(mktemp -d)
./build-lib.sh "$work/shim"
```

[build-lib.sh](build-lib.sh) produces `libnumkit_mpfr.so` and a private
build of `libnumkit_capi.so`. Compile the consumer with
`-I. -I../capi/include` and link with
`-L"$work/shim" -Wl,-rpath,"$work/shim" -lnumkit_mpfr -lgmp -lm`.
Keep both libraries in the build tree.

**Recompile all participants together.** The adapter implements a subset
of MPFR and has a private object layout, rounding constants and version
macros. Never install [mpfr.h](mpfr.h) or the linker symlink system-wide,
mix with system MPFR or load a plugin compiled against it. Use trusted
test inputs. The adapter allocates memory.

## Full upstream suites

The [full consumer experiment](upstream/README.md) builds GNU MPC, MPFI
and FLINT and runs their upstream tests with both system MPFR and
numkit. It uses a separate system-header adapter for clients that read
the MPFR object layout. See the [results and known failures](upstream/README.md#results-from-the-full-run)
before choosing which experiment to run.

## Comparing other libraries

Install the system MPFR and FLINT development headers, Python 3.10+ and
curl. With the build above, run the following from this directory.

```sh
python3 consumers.py "$work/shim"
```

[consumers.py](consumers.py) fetches selected C sources at pinned Git
commits. It compiles the same [driver](consumers.c) and upstream
translation units against MPFR and the adapter. It checks the runtime
dependencies, then compares exact rational representations of the
outputs, their signs and the return codes, including inexact directions
where available. A pair of components counts as one record.

| Consumer | Upstream sources exercised | Records |
| --- | --- | ---: |
| [GNU MPC 1.3.1](https://www.multiprecision.org/mpc/) | Complex addition, subtraction, conjugation and in-place negation with different real and imaginary rounding modes | 2,640 |
| [MPFI 1.5.4](https://perso.ens-lyon.fr/nathalie.revol/software.html) | Outward-rounded interval addition, subtraction, multiplication, square root and in-place negation | 660 |
| [FLINT 2.9.0](https://flintlib.org/) | Small inline integers and reduced fractions converted by `fmpz_get_mpfr` and `fmpq_get_mpfr` | 1,320 |

All 4,620 records matched on Ubuntu 24.04 ARM64 against MPFR 4.2.1
with GMP 6.3.0 and the distribution's FLINT 3.0.1 headers. The driver
uses 8, 24, 53 and 113 bits. The complex and FLINT cases
use all five rounding modes. MPFI chooses the directed modes for its
endpoints. Only the selected source files are rebuilt. The tests do not
cover whole-library behavior or certify interval enclosures.

## GNU Awk

This experiment rebuilds [GNU Awk](https://www.gnu.org/software/gawk/) 5.3.2
and its `intdiv` extension from unmodified sources. The
[arbitrary-precision mode](https://www.gnu.org/software/gawk/manual/gawk.html)
(`gawk -M`) uses MPFR throughout expression evaluation, conversions,
comparison, math functions and formatted output. Our Linux build imports
52 `mpfr_*` functions in the executable alone. GMP continues to handle
integers. The replacement uses [numkit's C interface](../capi/README.md)
for decimal arithmetic and has no fallback to MPFR.

Use a C11 compiler, make, Rust with Cargo, Python 3, GMP development files,
curl and tar with xz support. Install MPFR development files for the
reference build only. Start in `integrations/mpfr`, using paths without
spaces. [test-gawk.sh](test-gawk.sh) automates the following steps in a
disposable directory. Debian mirrors the upstream source archive.

```sh
set -eu
work=$(mktemp -d)
curl -fsSL https://deb.debian.org/debian/pool/main/g/gawk/gawk_5.3.2.orig.tar.xz -o "$work/gawk.tar.xz"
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
LC_ALL=C GAWK_NO_MPFR_WARN=1 "$work/numkit/gawk" -M -v PREC=113 \
    'BEGIN { printf "%.33g\n", sqrt(2) }'
```

[build.sh](build.sh) puts our include directory first and supplies a
private `libmpfr.so` symlink for configure and the linker. The resulting
ELF dependency is `libnumkit_mpfr.so`, which loads `libnumkit_capi.so`.
The version banner identifies the adapter as `numkit-adapter`. Keep the
build tree in place because the run paths are absolute.

[compare.py](compare.py) checks the runtime dependencies of **both** the
executable and the extension in both trees. It runs gawk's `mpfr-tests`
target in each and checks for failed comparisons even when make ignores
their exit codes. Some tests primarily exercise the GMP integer path.
It then runs the same AWK program over 40 seeded input pairs, printing
60 significant digits for each of 12 operations at 24, 53, 113 and 192
bits with all five rounding modes. It compares the output lines exactly.

On Linux x86-64 with GMP 6.3.0 and reference MPFR 4.2.2, both builds
passed all 21 upstream tests and all 9,600 formatted results matched.
The example printed `1.4142135623730950488016887242097`. This covers a
subset of gawk and a sample of its numeric behavior.

To check binary ties, directed rounding, in-place operations and ownership
under sanitizers, use the same build tree and [test.c](test.c).

```sh
lib="$work/numkit/target/release"
cc -std=c11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
    -I../capi/include number.c format.c test.c -L"$lib" -Wl,-rpath,"$lib" \
    -lnumkit_capi -lgmp -lm -o "$work/test"
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 "$work/test"
```

## How it works

- Each float owns a numkit Decimal and carries its binary precision.
  [number.c](number.c) computes a fresh value before releasing the old
  destination so in-place operations work. Default precision, rounding
  mode and exponent limits are thread-local to the adapter.
- A finite Decimal is converted to an integer ratio. GMP shifts and
  quotient/remainder operations round it to a binary significand with
  the requested mode. The result is an exact decimal representation of
  an integer times a power of two. Negative shifts use powers of five.
  The range check applies subnormal spacing and uses the previous
  rounding direction to resolve ties.
- Addition, subtraction, multiplication and remainder use the full
  numkit precision limit. Division, roots and powers use `2p + 32`
  decimal digits for a destination of `p` bits. Transcendentals use
  approximately `ceil(p log10(2)) + 32`. Shorter intermediate precision
  caused double rounding in directed modes during differential testing.
- [format.c](format.c) rounds stored values for the decimal e, f and g
  formats gawk emits. It delegates integer formats to GMP. Parsing uses
  libc to find the end of a decimal token and passes the original bytes
  to numkit.
- gawk inspects both arms of an integer/float union in
  `mpg_cmp_as_numbers`. Its parser can also replace a cleared integer
  zero with a float without initializing the float first. Negative tags
  distinguish our float from GMP's nonnegative allocation count in the
  first word. This depends on the tested gawk and GMP layouts.

## Limits

The adapter uses the C locale and supports only the calls and format
patterns needed here. Hexadecimal floats, locale grouping, general MPFR
format strings, full exception flag semantics and special-value behavior are
outside its scope. Guard digits cannot prove correct binary rounding.
Hard midpoints, extreme exponents and the sign of the reported rounding
error can differ from MPFR. Precision is limited to 1–1,000,000 bits,
with default exponent bounds of ±1,000,000. Individual numkit functions
can reach their own work limits earlier. Errors can yield NaN or abort.

This path allocates handles, integer temporaries and conversion buffers.
It can be expensive for large exponents or precisions. The allocation
checks for the bounded C arithmetic do not apply here.
