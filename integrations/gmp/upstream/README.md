# Testing the GNU libraries themselves

These Linux-only builds answer two different questions.

1. Which tests exercise numkit if we replace selected functions in the
   real GNU shared objects? Use this directory for the answer.
2. Which calls come from FLINT itself, and which come from its test
   drivers? Use the [combined adapter](../README.md) for that breakdown.

GMP is a dependency of MPFR. GMP has no MPFR dependency. Test the GMP
replacements in GMP's own suite, then use stock GMP with the modified
MPFR to isolate floating-point behavior. MPC, MPFI and FLINT can all link
to that MPFR build.

## Build

Use a private directory on LP64 Linux, GNU binutils and libtool-generated
release tarballs. Install Rust 1.94, GCC, make, m4, Python 3.9+, libclang,
and the GMP and MPFR development packages. Download the original GNU
`gmp-6.3.0.tar.xz` and `mpfr-4.2.1.tar.xz` into the same directory.
[build.sh](build.sh) verifies the digests.

```bash
root=$(mktemp -d)
integrations/gmp/upstream/build.sh /path/to/archives "$root/gnu"
```

Expect a nonzero status when tests fail. The script saves the baseline
before installing each replacement in the **build tree only**. Keep the
tree in place because the private shared objects use absolute run paths.
Inspect `logs/{gmp,mpfr}.csv` under the build directory, the kernel lists,
the link reports and the individual Automake logs. The default is three
jobs with a 60-second wall limit per test on the replacement runs.
`JOBS` and `TEST_TIMEOUT` override those settings. The stock runs use
the upstream defaults. Timeouts are inconclusive and remain in the counts.

To test consumers against the rebuilt MPFR, follow the additional
[consumer prerequisites](../../mpfr/upstream/README.md#reproduce) and run

```bash
export NUMKIT_NATIVE="$root/gnu/native"
for package in mpc mpfi flint
do
    integrations/mpfr/upstream/run.sh "$package" native "$root/$package" ||
        echo "Inspect $root/$package/results"
done
```

## How the replacement works

[relink.py](relink.py) collects the PIC objects from each release's own
libtool link command. It checks that the selected names exist, weakens
their original definitions, and supplies strong definitions from the
adapters. It preserves the shared library's SONAME. The two builds replace
34 GMP and 80 MPFR symbols. Other functions, assembly, private helpers and
inlined operations can still run original code. MPFR and the adapter
share TLS exception flags and exponent limits. Decimal conversion and
binary rounding still depend on GMP. There are no missing-function
stubs in the relinked libraries.

A trace records a completed result at least once in a test executable.
It does not count assertions or prove that every call to the function
under test used numkit. Reference calculations, setup, and indirect calls
inside another function may set the same marker. Match by test path to
avoid counting other processes such as the compiler. For GMP, normalization
alone does not qualify. For MPFR, a call that stops before converting a
Decimal result back to binary does not qualify.

For MPFR, `logs/mpfr.csv` also has one `decimal_<operation>` column per
linked arithmetic import in `logs/decimal-kernels.txt`. The linker wraps
the C API calls and records each operation once per process on return.
A one in `decimal_add` means a Rust addition returned, even if the test
later failed or the result never made it back to binary. Parsing,
formatting and inspecting a Decimal do not count. The `tgamma` and
`tzeta` programs retain upstream algorithms to exercise these operations
in larger calculations. See [the direct and standalone tests](../../mpfr/upstream/README.md#testing-numkit-directly)
for separate checks of numkit's own implementations.

These are conformance experiments with known wrong results. Never
install the replacements globally or use them in production.

## Continue testing

For a short edit and test cycle after the first build, use the original
test executables with a freshly relinked MPFR. This preserves the full
run's shared libraries and all of its logs.

```bash
TEST_TIMEOUT=300 integrations/gmp/upstream/recheck.sh "$root/gnu" tversion tasin tcos tlog tsin
```

[recheck.sh](recheck.sh) uses a new directory for each run and preloads
the rebuilt library only for the selected test and its dependency check.
The script verifies the dependency path, saves each test's log and exit
status, and returns failure if any selected program fails.

The [manual workflow](../../../.github/workflows/gnu-arithmetic.yml)
runs both GNU suites and optionally the three consumers. Choose the
per-program timeout for the GNU suites in the dispatch form. Failed tests
keep the job red. The workflow uploads diagnostics and manifests even
after test failures. A new manual workflow becomes available for dispatch
once present on the repository's default branch.

### MPFR reruns

Use `TEST_TIMEOUT=300` for a conformance run on a four-core machine.
A 60-second run remains useful for comparing timeouts with the initial
baseline. For example, to recheck the slower programs after a build:

```bash
TEST_TIMEOUT=300 integrations/gmp/upstream/recheck.sh "$root/gnu" tcompound terf tsum tzeta
```

The source build uses MPFR 4.2.1's private unbounded-exponent accessor
for addition and subtraction. The standalone consumer adapter uses only
the public layout. Check the sentinel and accessor in `src/mpfr-impl.h`
before updating the source build to a different release.

### Initial MPFR findings

| Initial symptom | Programs | Tracking issue |
| --- | ---: | --- |
| Finite results and rounding direction | 10 | [#815](https://github.com/ericlagergren/numkit/issues/815) |
| Elementary functions with reduced exponent ranges | 12 | [#816](https://github.com/ericlagergren/numkit/issues/816) |
| Arithmetic range checks and flags | 12 | [#817](https://github.com/ericlagergren/numkit/issues/817) |
| Special values and exception flags | 6 | [#818](https://github.com/ericlagergren/numkit/issues/818) |
| Powers, exponentials and AGM | 9 | [#819](https://github.com/ericlagergren/numkit/issues/819) |
| Decimal expansion limit | 13 | [#820](https://github.com/ericlagergren/numkit/issues/820) |
| Initial 60-second timeouts | 12 | [#821](https://github.com/ericlagergren/numkit/issues/821) |

These categories partition the first 74 failures. The signed-zero
mismatch in `tsub` surfaced on retry and is covered by #817. Its original
timeout is counted only in the last row.
