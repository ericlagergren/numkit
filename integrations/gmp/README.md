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
