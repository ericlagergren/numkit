# Compare two revisions from a downstream client

Use a Linux checkout, Python 3.11 or later and two compatible Git commits.
Run from the repository root. Replace `BASE` with the baseline commit.
Move any existing `kernel-results` directory first. The [driver](run.py)
creates a new one and builds two archives, so commit any changes you
want to measure.

```sh
python3 tools/kernels/test_run.py
python3 tools/kernels/run.py BASE HEAD scalar numeric wide moments ntt scratch destinations storage
```

Select only relevant suites. `storage` requests both core and `alloc`
builds. The
[workflow](../../.github/workflows/kernels.yml) compares the tested
merge and its base on pull requests labeled `full-ci`. The weekly run uses
the newest first-parent commit at least seven days old, falling back to
the previous commit for younger histories. Compare each architecture
separately. The x86-64 job also exports public signatures for core,
`alloc` and all features.

## Read the output

The same [probe](probe.rs) links against each locked release build.
Each pair shares a deterministic seed and alternates which revision goes
first. Wide and moments inputs stay fixed. Compare both medians, the median
of paired base/candidate times and variation across seeds. Repeat close
results on another host. Matching case sets, counts and fingerprints
catch regressions. Use [independent tests](../../VERIFICATION.md) to check
arithmetic.

| Output | Interpretation |
| --- | --- |
| `samples.csv` | Suite, seed, revision (0 base, 1 candidate), case, count, elapsed ns, digest and two zero placeholders. Timing has no allocation instrumentation. |
| `memory.csv` | Separate counter process. Divide allocation calls by operation count. Peak additional requested bytes cover the loop, excluding input generation and output. Scalar loops must allocate zero times. |
| `ctfe.csv` | With `scalar`, compilation time for [constant evaluation](ctfe.rs) in fresh metadata-only compiler runs. |
| Standard output | BID128 and BID256 sum/dot sizes, first successful stack budget in KiB for a dot lifecycle, executable section sizes and timing summaries. Stack attempts run in isolated processes and include thread overhead. |

For an API inventory, generate separate docs and give [inventory.py](inventory.py)
the default and allocation-backed directories in that order. Signatures
show const methods and mixed operands. Inspect source to trace dispatch.

```sh
cargo doc --locked --no-deps --target-dir target/core-doc
cargo doc --locked --no-deps --features alloc --target-dir target/alloc-doc
python3 tools/kernels/inventory.py target/core-doc/doc/numkit target/alloc-doc/doc/numkit > kernel-results/methods.csv
```

## Workload limits

- The rational cases use odd numerators and a shared power of two.
  [KernelPairs](../../proofs/KernelPairs.lean) models the schedule and
  remainder bound.
  The [rational reuse example](../../docs/rational-reuse.md) measures
  checked sums and dot products over repeated groups of fractions.
- For decimal256, compare the previous dense core layout with 32-position
  `SparseSum` and `SparseDot` only where both fit. Both `alloc` builds use
  adaptive storage. [Borrowed storage tests](../../crates/numkit/tests/decimal256_storage.rs)
  exercise full capacity separately.
  The [sparse reductions example](../../docs/sparse-reductions.md)
  measures complete sum and dot streams with and without sharding.
- `scratch` compares decimal remainders at exponent gaps 2,097,153 and
  2,097,151. Both square repeatedly. The second also multiplies at every
  step. Widths count 19-digit words. Single products and squares are
  controls. Scratch grows to the largest request within one remainder.
  Dropping all results must restore the original live byte count.

## Reusable decimal destinations

Run `python3 tools/kernels/run.py BASE HEAD destinations` on two revisions
that support `Context::mul_into` and `Context::fma_into` with a mutable
`Decimal`. The native jobs run this suite with alloc on both CPUs.

- `batch-N-K` starts with `Decimal::ZERO` and stores K equal-width products
  of N decimal limbs in the same destination. Timing includes setup and teardown.
- `warm-N` and `cold-N` time one multiplication with the previous result
  still in the destination. The cold case follows a 128 MiB sweep outside
  the timer to create cache pressure.
- `return-N` measures the returning `Context::mul` method. `mixed-fma` times
  eight multiply-adds with a single destination across changing widths.

A destination can reuse the coefficient allocation while it remains large.
The counted driver allows one scratch allocation per product in the warm,
cold and mixed cases. It checks that dropping the destination releases its
storage and that an exact large ratio avoids a precision-sized dividend.

## Application workloads

Run `cargo bench --locked --features alloc --bench workloads` for one
build or `python3 tools/kernels/run.py BASE HEAD workloads` for 20 pairs.
Both use [the same driver](workloads.rs) and [the example inputs](../../crates/numkit/examples/README.md).
The driver checks every published Treasury price and yield, all three
reports and 63 independently constructed CBOR byte strings before timing.
A bill quote uses one pre-parsed row. An audit, close, invoice or clock fit
uses the whole input. ECB parsing, encoding and decoding use one field.

The `fx-line-fixed64` and `fx-line-fixed128` rows use identical inputs and
return the same integer cents and two-place EUR text. Each operation parses
one signed amount and one rate, divides foreign units by the ECB quote
(foreign units per euro), rounds once to cents with ties to even, and formats
the result into a new string. Each cycle includes four synthetic amounts
for every archived USD, JPY and GBP quote and four synthetic half-cent
ties at a rate of two. Before timing, integer quotient and remainder
calculations and integer formatting check the results for all 256 lines.
The paired driver alternates which width runs first with the seed and
keeps the input order fixed. Compare the two fingerprints and counts
within each build. A timing ratio between revisions refers to the same
width on both sides.

The [nullable invoice comparison](../../docs/nullable-invoices.md) starts
from two text columns, totals rounded cents and checks packed output
and offsets. It measures scalar loops, valid runs and compacted columns
at three fixed widths with allocation counters.

The paired run records compiler, host, flags and input hashes in
`environment.txt`. The last column reports the median absolute deviation
of paired speed ratios. A same-revision run measures host noise.

For a full payment column, the [payment example](../../docs/batch-payments.md)
checks and times parsing, conversion and packing together. It compares
both paths on identical buffers and counts allocations during the calls.

The separate `batch_parse` benchmark adds synthetic payment adjustments
from seed 917203 at 7, 1,024 and 65,537 fields. Every seventh row is a
credit before zeroing retries, every seventeenth is zero and every fifth
uses whole units. Failure timings divide by rows visited through the
first error. Payment labels include the input size so a first-row failure
identifies its batch even when the visited count is one. The initial check
verifies exact cents and an unchanged suffix.

When both revisions have `CompactBall`, the paired `workloads` run also
saves `ball-chains-0.csv` (base) and `ball-chains-1.csv` (candidate).
Both use the same [chain probe](../noalloc/examples/chains/mod.rs).
These are separate nine-sample timings **with** allocation counting.
Compare widths and retries as well as time and peak bytes per chain.
See [decimal ball arithmetic](../../docs/ball-arithmetic.md) for the cases.

The workload run also builds the same [isolation benchmark](../../crates/numkit/benches/isolation.rs)
against both revisions on each native runner. The two covers can legitimately
differ. See `isolation-0.csv` (base) and `isolation-1.csv` (candidate) for
split counts, stopping reasons, simple and unresolved counts and median
microseconds. The driver passes `--short` to cap both degree-20 cases at
64 splits. Use `cargo bench --locked --features alloc --bench isolation`
for the 20,000-split comparison from [PR #576](https://github.com/ericlagergren/numkit/pull/576).

## Word kernels and caller-owned Scratch

Both revisions must expose the Scratch destination methods. For a native
comparison use the **arithmetic** option of the manual kernel workflow, or
run the following commands on Linux. The oracle uses the system
`libmpfr.so.6`. The checked-in Rust tables require no generator at build time.

```sh
python3 tools/kernels/run.py BASE HEAD elementary products divisions reuse
bash tools/kernels/word_check.sh
python3 tools/word_series.py
git diff --exit-code -- crates/numkit/src/elementary/approx
bash tools/kernels/rectangular.sh HEAD
```

- `elementary` measures directed Decimal at 7, 16, 34, 70, 100, 256 and
  1024 digits and the bounded runtime Gaussian word kernel. The
  `bid128-const` cases call the const implementation at runtime.
- `products` varies the long/short ratio from 1 to 64 within 65,536 words.
  `warm-NxR` uses one destination and Scratch for widths N and N×R.
  `batch-N-K` includes construction and destruction for K products.
- `divisions` creates one destination and Scratch per batch.
  `div-N-W-K-mixed` requests 19×N×W decimal digits for K divisions
  by an N-word divisor. Mixed batches alternate two distinct divisors.
- `reuse` sweeps 128 MiB before timing each cold product. The mixed case
  runs eight FMAs with a single Scratch and destination at varying sizes.
  The counted process reports retained Scratch bytes on stderr by measuring
  the change in live allocation size on drop. It excludes the destination.
  Warm/cold products and mixed FMAs check full results against returning
  methods outside timing. Only their exponents enter the timed probe digest.

[The oracle](../word_oracle.py) generates exactly representable dyadic
inputs, including neighbors of binary exponent boundaries, positive integers
and the Stirling shift thresholds. For each input
[the checker](word_check.rs) rounds directed MPFR endpoints under all ten
modes at 13 precisions from 1 to 70 digits. If the upper bound for erf is
one, strict monotonicity below one resolves the open endpoint when the
lower bound already exceeds 1 − 10⁻¹⁰⁰. Every other ambiguity fails.

The optional [rectangular probe](rectangular.rs) runs in a disposable git
archive. It checks three implementations against the direct product at a
3:2 ratio and rotates their order over nine samples. Each output row gives
`shape,short_words,algorithm,ns_per_product`. Algorithms 0, 1 and 2 are the
current block dispatcher, direct schoolbook and experimental Toom-3×2.
Root preparation and allocation are outside timing.

See [local results and limits](../../crates/comparison/arithmetic.md).
