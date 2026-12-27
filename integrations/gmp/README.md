# FLINT with the numkit GMP and MPFR adapters

This Linux experiment measures arithmetic reached through GMP calls in
FLINT 2.9.0 and its default C tests. The GMP layer is a **partial link-time
adapter**. It needs GNU ld, LP64 and 64-bit GMP limbs without nails. Use it
only in private builds with trusted inputs.

## Run

Use the [MPFR consumer setup](../mpfr/upstream/README.md) with Rust 1.94,
GMP, MPFR development headers, Clang, GCC, Python 3 and binutils. From
the repository root, run each configuration in a fresh directory.

```bash
work=$(mktemp -d)
for backend in reference numkit combined
do
    integrations/mpfr/upstream/run.sh flint "$backend" "$work/$backend" ||
        echo "See $work/$backend/results for failures"
done
```

The reference configuration links the system libraries. The numkit
configuration replaces MPFR. The combined configuration also redirects
the GMP functions below. Each job runs all default test programs, with
four workers and a 300 second wall-time limit per executable by default.
Set `JOBS` and `TEST_TIMEOUT` to override these. A timeout counts as a
failed test and provides no numerical verdict.

## What runs in numkit

[build.sh](build.sh) builds a private Rust shared object and two copies
of [wrap.c](wrap.c). GNU ld redirects external calls from the FLINT library
and test programs separately. The FLINT wrappers have hidden visibility.
The MPFR adapter's internal use of GMP to convert significands and round
binary results stays separate. These hooks do not affect system libraries.

| Interface | Redirected operations |
| --- | --- |
| `mpz` | Add, subtract, multiply, signed multiply by a word, unsigned word variants, addmul and submul including word variants, exact division including by a word, floor/ceiling/truncated quotient, remainder and paired division, modulus |
| `mpn` | `add_n`, `sub_n`, `mul_1`, `addmul_1`, `submul_1` |
| `mpq` | Add, subtract, multiply, divide, and separately recorded canonicalization |

The integer path uses numkit's `Fixed256<0>` and `BigFixed<0>`. Scale zero
means each coefficient represents an integer. The low-level path uses
two-word blocks with a carry or borrow. The rational path uses
`numkit::Rational`. GMP owns the input and output objects. Each wrapped
operation computes its answer through numkit, including when an output
aliases an input. An unsupported range or internal arithmetic failure
aborts that test instead of substituting an answer.

Other calls, including allocation, shifts, bit operations, random generation,
GCD, general multi-limb products and many division variants, still use GMP.
Inlined code and internal calls within GMP are outside this measurement.
FLINT also implements much of its own arithmetic. For example, its
[`fmpq_add`](https://github.com/flintlib/flint/blob/e143df4b0f19d2f841e36234a12b69f48c4359b9/fmpq/add.c)
uses small-integer operations or combines `fmpz` values. A fraction test
can therefore exercise numkit integer arithmetic without calling numkit
rational arithmetic from the library.

## Interpret the results

Read `results/combined.csv` alongside `tests.tsv`, the per-test failure logs
and `wrapped.txt`. A marker means one or more calls in an executable.
The report counts each program once per column, including programs that
later fail. Columns overlap.

- `flint.*` records calls linked in the shared library. `driver.*` records
  calls linked in a test executable, including inline functions, test
  setup and expected-answer calculations. These categories describe
  where the call was linked. They cannot distinguish every call's purpose.
- `z_enter`, `n_enter` and `q_enter` record entry. `integer`, `limbs`
  and `rational` record a returned result. `int_any` combines both integer
  paths. `reduce` tracks normalization and is excluded from arithmetic.
- `both` and `either` take the intersection and union of the integer and
  rational program sets, pooling both origins. `decimal` records a
  completed result conversion in the MPFR adapter. `mpfr.entry` detects
  instrumented calls beyond `mpfr_free_cache`. FLINT often calls
  [that function during cleanup](https://github.com/flintlib/flint/blob/e143df4b0f19d2f841e36234a12b69f48c4359b9/memory_manager.c#L233),
  recorded under `mpfr.cleanup`.
- `status` is the process return code (0 for success, 86 for an explicit
  MPFR adapter stop, 124 for timeout, negative numbers for signals).

Both sides of an upstream comparison can call the same shim. A passing
test establishes compatibility with that test, with no guarantee of
independent validation. [check.c](check.c) separately compares a deterministic
transcript against stock GMP, including negative divisors, crossed aliases,
large coefficients, word carries and in-place rational results. The audit
rejects residual imports of the selected GMP symbols and accidental links
to system MPFR.

## GNU libraries

To run the GMP and MPFR test suites directly, or to link consumers to
a rebuilt MPFR, see [the source build](upstream/README.md).

## FLINT 2.9.0 results on ARM64

The [initial comparison](https://github.com/ericlagergren/numkit/actions/runs/52179213365)
used the same 2,247 default programs and 300-second limit per program
on Ubuntu 24.04. These counts describe commit `4b82bbb1` before the
padding fix.

| Backend | Passed | Failed |
| --- | ---: | ---: |
| Stock GMP and MPFR | 2,246 | 1 |
| MPFR adapter with stock GMP | 2,242 | 5 |
| Both adapters | 2,239 | 8 |

| Returned numkit operations | Programs | Passed |
| --- | ---: | ---: |
| Integer from libflint, mpz or mpn | 1,652 | 1,646 |
| Rational from libflint, mpq | 2 | 2 |
| Integer including drivers | 1,674 | 1,668 |
| Rational including drivers | 15 | 15 |
| Both integer and rational including drivers | 14 | 14 |
| Either integer or rational including drivers | 1,675 | 1,669 |
| MPFR adapter Decimal result | 11 | 8 |

Only `fmpz_poly_q/test/t-all` and `fmpz_poly_q/test/t-evaluate` completed
numkit rational arithmetic from libflint. The shared library imports
`mpq_div` and `mpq_canonicalize` among the wrapped mpq calls. The other
13 rational hits were in test drivers. There were 18 programs with an
instrumented MPFR entry beyond cache cleanup. Only 11 reached result
conversion. See the [earlier analysis](../mpfr/upstream/README.md#flint)
for the five failures shared by the MPFR-only and combined builds.

The additional failures were a [Taylor shift timeout](https://github.com/ericlagergren/numkit/issues/830)
and [two mulmod_preinv discrepancies](https://github.com/ericlagergren/numkit/issues/829).
Both discrepancies reproduced on x86-64. The tests read the raw limbs
of reduced operands at the divisor's width. When a remainder shrank,
some high limbs still held dividend data. Clearing the padding within
allocated storage made both unmodified programs pass on x86-64. The
adapter checks this behavior for a one-word remainder and a zero remainder.
