# numkit-rayon

This standalone crate adds parallel decimal batches, exact reductions and
statistics to slices.
Use a path dependency on `integrations/rayon` and import `ParallelBatch`
for elementwise arithmetic, `ParallelReduce` for sums and dot products
or `ParallelMoments` for bounded decimal statistics.
The adapter uses Rayon 1.12 and enables numkit's `alloc` feature. The
numkit crate itself has no dependency on this adapter or on Rayon.

```rust
use numkit::{Bid64, Fixed32, Rounding};
use numkit_rayon::ParallelReduce;

let half_even = Rounding::HalfEven;
let terms = [Bid64::MAX, Bid64::ONE, -Bid64::MAX];
let sum = terms.par_exact_sum(2)?;
assert_eq!(sum.finish_round(half_even).0, Bid64::ONE);

type T = Fixed32<1>;
let x = [T::from_raw(5); 2];
let y = [T::from_raw(1); 2];
// Each chunk contributes 0.05. Rounding the exact total once gives 0.1.
let dot = x.par_exact_dot(&y, 1)?;
assert_eq!(dot.finish_round::<1>(half_even)?, T::from_raw(1));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Results and limits

Both operations return numkit accumulators. You can add terms, merge
other exact states or finish directly in the desired scale, rounding mode
or decimal context. Empty slices return empty states.

| Input | Sum and dot states | Limits |
| --- | --- | --- |
| BID, DPD, Fixed, Numeric | `ExactSum`, `ExactDot` | Term count and available storage |
| Compact64, Scaled, DotNetDecimal | `SparseSum`, `SparseDot` | 32 distinct base-10¹⁸ positions, including canceled positions |
| Decimal | `DecimalSum`, `DecimalDot` | Default `MAX_PRECISION` span across input terms or exact products |
| All rational widths | `RationalSum`, `RationalDot` | Available memory, with bounded inputs widened before arithmetic |

```rust
use numkit::{Context, Decimal, Rational};
use numkit_rayon::ParallelReduce;

let terms = [Decimal::new(1, -5000), Decimal::ONE, Decimal::new(-1, -5000)];
let mut context = Context::new(10)?;
assert_eq!(terms.par_exact_sum(2)?.finish_round(&mut context), Decimal::ONE);

let v = [Rational::new(1, 2)?, Rational::new(1, 3)?];
assert_eq!(v.par_exact_dot(&v, 1)?.into_inner(), Rational::new(13, 36)?);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Independent FFT frames

Import `ParallelFft` for slices of complex BID or DPD samples. The ten
interchange formats use numkit's serial transform inside each frame,
including its twiddle rounding, range checks and inverse normalization.
Frames remain contiguous and in order. This parallelizes a batch of
transforms. A single frame runs serially.

```rust
use numkit::{Bid64, Complex, FftDirection};
use numkit_rayon::ParallelFft;

type Sample = Complex<Bid64>;
let zero = Sample::new(Bid64::ZERO, Bid64::ZERO);
let one = Sample::new(Bid64::ONE, Bid64::ZERO);
let x = [one, zero, zero, zero, zero, zero, zero, zero];
let y = x.par_fft(4, FftDirection::Forward)?;
assert_eq!(y, [one, one, one, one, zero, zero, zero, zero]);

// Bound the reusable workspace to two concurrent three-point transforms.
let mut work = vec![zero; 2 * Sample::fft_scratch_len(3)?];
let z = [zero; 15].par_fft_with_scratch(3, FftDirection::Inverse, &mut work)?;
assert_eq!(z, [zero; 15]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Both methods copy the input into a new output vector. The automatic
form allocates one workspace per active lane, at most the smaller of the
frame count and the current Rayon pool size. Radix two uses no scratch.
For Bluestein, each complete workspace supplied to `par_fft_with_scratch`
allows one lane, so even one workspace suffices for a nonempty batch.
The active lanes split whole frames as evenly as possible and reuse
their storage. The unused scratch suffix stays untouched.

`FftError::Length` reports an unsupported frame length or an incomplete
last frame. Empty input still requires a supported length. Next come
the scratch capacity check and fallible reservations. On a transform
failure, `FftError::Frame` gives the first failing frame index in input
order and the original error. Later frames can have run and modified
active scratch. No partial output is returned.

See the [serial and parallel comparison](FFT.md) for sample timings.

## Statistics on bounded decimals

`ParallelMoments` supports all 21 bounded formats. Each method returns
the original streaming state with its default capacity. A paired
operation matches observations by index.

| Slice method | State | Positions per column |
| --- | --- | ---: |
| `par_exact_variance` | `ExactVariance` | 16 |
| `par_exact_covariance` | `ExactCovariance` | 16 |
| `par_exact_higher_moments` | `ExactHigherMoments` | 64 |
| `par_exact_regression` | `ExactRegression` | 16 |

```rust
use numkit::{Fixed64, Population};
use numkit_rayon::ParallelMoments;

type T = Fixed64<0>;
let x = [1, 1, 4].map(T::from_raw);
let y = [5, 5, 11].map(T::from_raw);
let fit = x.par_exact_regression(&y, 2)?;
assert_eq!(fit.slope_exact()?.raw(), 2);
assert_eq!(fit.intercept_exact()?.raw(), 3);
let v = x.par_exact_variance(2)?;
assert_eq!(v.variance_exact(Population::Entire)?.raw(), 2);
assert_eq!(v.variance_exact(Population::Sample)?.raw(), 3);
let h = x.par_exact_higher_moments(2)?;
assert_eq!(h.fourth_exact()?.raw(), 6);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Positions are powers of 10¹⁸. Once occupied they count even if later
terms cancel. The union of occupied positions is independent of the
partition, so changing the chunk size cannot recover capacity. A large
exponent spread can also exhaust temporary space when finishing a higher
moment. Use a serial state with a larger capacity in that case.
Centering, dividing and rounding take place only on the final state.
Sample size and constant predictor checks also happen there.

## Elementwise batches

`ParallelBatch` calls the existing decimal batch kernels on consecutive
chunks. All 21 bounded formats support `par_batch_mul`, `par_batch_div`
and `par_batch_mul_add`. All inputs have the same type. Every operation
takes an explicit rounding mode and the fused product plus addend rounds
only once.

```rust
use numkit::{Bid64, ConversionError, Fixed64, Rounding, Status};
use numkit_rayon::{Error, ParallelBatch};

let mode = Rounding::HalfEven;
let x = [Bid64::ONE, Bid64::ZERO, Bid64::ONE];
let y = [Bid64::ZERO, Bid64::ZERO, Bid64::ONE];
let mut output = [(Bid64::ZERO, Status::EMPTY); 3];
x.par_batch_div(&y, &mut output, mode, 2)?;
assert!(output[0].1.contains(Status::DIVISION_BY_ZERO));
assert!(output[1].0.is_nan());
assert_eq!(output[2], (Bid64::ONE, Status::EMPTY));

type T = Fixed64<0>;
let x = [12, 2, 9].map(T::from_raw);
let y = [3, 0, 3].map(T::from_raw);
let mut output = [T::from_raw(-1); 3];
assert_eq!(x.par_batch_div(&y, &mut output, mode, 1), Err(Error::Element {
    index: 1, source: ConversionError::DivisionByZero,
}));
assert_eq!(output.map(T::raw), [4, -1, -1]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Lengths must match. The adapter checks the right operand, any addend
and the destination before checking the chunk size, which must be
positive even for zero rows. These checks leave the destination untouched.
One chunk runs on the calling thread. Longer batches use the current
Rayon pool.

- BID and DPD kernels write value and status pairs directly to disjoint
  destination slices. Exceptional values do not interrupt later rows.
- Fixed, Numeric, Compact, Scaled and .NET kernels write checked results.
  On failure `Error::Element` identifies the first failing row in input
  order. Only earlier rows are committed. Parallel calls reuse one
  temporary buffer of up to `min(rows, 2 × workers × chunk_size)`
  elements to keep speculative writes private. Allocation follows the
  usual Rust `Vec` policy.

### Batch measurements

Run the [batch comparison](examples/batch_crossover.rs) from this directory.

```sh
cargo +1.94.0 build --locked --release --example batch_crossover
for run in 1 2 3 4 5
do
    taskset -c 0-2 target/release/examples/batch_crossover > "target/batches-$run.csv"
done
```

The comparison uses the serial batch kernel and a warm three-worker
Rayon pool with 1,024 rows per chunk and half-even rounding. Fixed64
multiplication and division use increasing raw integers at scale two. BID64 fused
multiply-add and DPD64 division use repeating five-element columns
with varying exponents. The fused addend is one. Each measurement first
checks every output, including IEEE encodings and flags.

Each process alternates the order of the two implementations across
11 pairs of timings. A timing averages `max(1, floor(16384 / rows))`
calls. Columns and output buffers are allocated before timing. The
parallel times include scheduling, scratch allocation and prefix copies
where applicable. The [raw results](batches.csv) record the third,
sixth and ninth ordered timings per implementation in nanoseconds per
call. Each table entry gives the median across five processes of
serial median time divided by parallel median time. Parentheses count
processes in which the parallel median was lower.

The shared Linux x86-64 host exposed five logical AMD EPYC 9V74 CPUs
and a four-CPU quota. Each benchmark process was restricted to CPUs
0–2. Other builds shared the host and quota. These sample points depend
on the CPU, workload, chunk size and contention. The adapter makes
no automatic crossover decision beyond its single-chunk path.

| Rows | Fixed64 multiply | Fixed64 divide | BID64 fused multiply-add | DPD64 divide |
| ---: | ---: | ---: | ---: | ---: |
| 256 | 0.98 (0) | 1.00 (3) | 1.00 (1) | 0.98 (2) |
| 1,024 | 0.99 (1) | 1.00 (1) | 1.00 (2) | 1.00 (2) |
| 2,048 | 0.32 (0) | 0.42 (0) | 0.79 (0) | 0.99 (2) |
| 3,072 | 0.46 (0) | 0.58 (0) | 0.75 (0) | 0.96 (2) |
| 4,096 | 0.52 (0) | 0.67 (0) | 0.62 (0) | 1.05 (5) |
| 8,192 | 0.55 (0) | 0.66 (0) | 1.03 (4) | 1.58 (4) |
| 16,384 | 0.54 (0) | 0.69 (0) | 1.43 (4) | 1.38 (5) |
| 65,536 | 0.50 (0) | 0.71 (0) | 1.12 (5) | 1.49 (5) |
| 262,144 | 0.54 (0) | 0.63 (0) | 1.50 (5) | 1.50 (5) |

Up to 1,024 rows both paths execute the serial kernel. At larger
sampled sizes, the median first favored Rayon at 4,096 rows for DPD64
division and 8,192 rows for BID64 fused multiply-add. Individual runs
varied in direction around those sizes. For both checked Fixed64
kernels, serial execution was faster in every multi-chunk run through
262,144 rows. The checked path pays for staging and copying results in
addition to scheduling. Prefer the serial batch kernels for these
Fixed64 inputs at the tested sizes.

## Reduction scheduling and failures

The last argument is the maximum number of elements or pairs per chunk.
Paired operations check lengths first. All methods reject a zero chunk size
even for empty slices. A single chunk runs
on the calling thread. For longer slices, the current Rayon pool processes
consecutive chunks in batches of at most twice its worker count. Use
`ThreadPool::install` to choose a custom pool. Chunk boundaries depend on
input length and chunk size alone.

The caller merges results serially in increasing slice order. Each worker
accumulates unrounded terms. Only the final caller-selected operation
rounds. Live partial states are bounded by the batch size, though their
storage can still grow with the input. More chunks mean more serial merges.

A chunk can exceed a limit by itself or when combined with earlier terms.
If building or merging a later chunk fails, the caller replays it against
the preceding total to recover the first failure. `Error::Element` gives
its zero-based index in the original slice. Workers may already have
processed later inputs, but those results never escape. Allocation failures
can depend on available memory.

## Reproduce the comparison

Run from this directory.

```sh
cargo test --locked
cargo run --locked --release --example crossover
```

The [example](examples/crossover.rs) compares serial `ExactSum` and
`ExactDot` loops with four Rayon workers and 4,096 terms per chunk on
repeating BID64 inputs with cancellation. It checks final bits and flags
before timing. Each measurement includes one half-even finalization.
The parallel run includes dispatch to a warm pool, even for single-chunk
inputs. Pool creation and input generation are outside the timed region.
The CSV reports median nanoseconds per reduction over 11 batches,
alternating which path goes first.

Three runs on a shared AMD EPYC 9V74 Linux host with a four-CPU quota
and rustc 1.101.0 gave these ratios of serial to parallel median time.
Each cell lists the three runs in order. Values above 1 favor Rayon.

| Terms | Sum | Dot |
| ---: | --- | --- |
| 1,024 | 0.26, 0.20, 0.51 | 0.34, 0.18, 0.39 |
| 4,096 | 0.89, 0.25, 0.77 | 0.92, 0.22, 0.90 |
| 8,192 | 0.93, 0.10, 0.80 | 0.94, 0.89, 0.86 |
| 16,384 | 1.57, 1.02, 1.09 | 0.94, 0.95, 1.03 |
| 65,536 | 1.13, 1.05, 1.19 | 0.93, 0.56, 1.50 |
| 262,144 | 1.32, 0.83, 1.07 | 1.15, 0.94, 1.59 |
| 1,048,576 | 1.02, 1.01, 2.19 | 0.93, 1.07, 1.74 |

The serial loop won through 8,192 entries in every run. The first
sampled win for sums came at 16,384, while the dot product crossed over
at different sizes. Concurrent work varied substantially. Even the
largest input failed to show a consistent dot-product advantage. Measure
the actual workload, worker count and chunk size before choosing a cutoff.

### Statistics measurements

Run `cargo run --locked --release --example crossover -- moments`
to repeat the comparison for population variance, fourth central moment
and regression slope. The inputs, finalization checks, worker count,
chunk size and median calculation match the reductions above. The three
runs below used a shared Linux host with four CPUs available to the job
and rustc 1.101.0.

| Rows | Variance | Fourth moment | Slope |
| ---: | --- | --- | --- |
| 1,024 | 0.79, 0.81, 0.83 | 0.78, 0.80, 0.85 | 0.73, 0.83, 0.85 |
| 4,096 | 0.79, 0.88, 0.87 | 0.89, 0.85, 0.92 | 0.90, 0.90, 0.90 |
| 8,192 | 0.99, 1.57, 1.43 | 1.44, 1.78, 1.29 | 1.65, 1.39, 1.13 |
| 16,384 | 1.73, 1.77, 1.37 | 1.94, 1.81, 1.42 | 2.09, 1.87, 1.38 |
| 65,536 | 2.40, 1.84, 2.27 | 2.22, 1.83, 1.69 | 2.52, 2.41, 1.85 |

For this workload all three operations were slower through 4,096 rows.
At 8,192 rows the variance comparison depended on the run. At 16,384
and 65,536 rows all three favored parallel execution across all runs.

### DPD64, Decimal and Rational measurements

Run the [representation comparison](examples/crossover/representations.rs)
from this directory.

```sh
cargo test --locked --example crossover
cargo build --locked --release --example crossover
../../target/release/examples/crossover representations --check
for run in 1 2 3
do
    ../../target/release/examples/crossover representations > "../../target/representations-$run.csv"
done
```

The additional mode uses the BID64 comparison's two repeating sequences
and the five statistics sizes above. All formats receive the same exact
numbers. DPD64 uses exact parsing, Decimal uses decimal parsing and
Rational uses exact ratios converted from the Decimal inputs. This is
a cancellation workload with short repeating coefficients. Other
coefficient lengths, exponent spans and denominator distributions can
change both arithmetic and merge costs.

Before timing each row, compare serial and parallel finalizations.
For DPD64 compare result bits and flags. For Decimal use a fresh
16-digit half-even context each time and compare total order, including
the exponent and zero sign, plus status flags. For Rational compare the
exact results without rounding. The adapter exposes moment and regression
operations only on bounded decimals. The `--check` option executes
all 45 comparisons without timing.

The same four-worker pool, 4,096-term chunks, 11 alternating batches
and half-even rounding used above apply here. Each batch processes
65,536 terms or pairs in repeated reductions at the indicated size.
Wall time includes dispatch to the warm pool, ordered merging and
finalization. Input generation, conversion, correctness comparisons
and pool construction are outside the timed loops.

The [three runs](representations.csv) used Rayon 1.12.0 and rustc
1.101.0 release builds on a shared AMD EPYC 9V74 Linux host. The
process had a four-CPU quota, five logical CPUs available for scheduling
and no affinity pinning. Each cell gives the median of the three
serial-to-parallel ratios, followed by the number of runs in which
Rayon was faster. The columns give the number of rows per reduction.

| Operation | 1,024 | 4,096 | 8,192 | 16,384 | 65,536 |
| --- | ---: | ---: | ---: | ---: | ---: |
| DPD64 sum | 0.37 (0) | 0.74 (0) | 1.29 (3) | 1.44 (3) | 1.75 (3) |
| DPD64 dot | 0.43 (0) | 0.71 (0) | 1.35 (3) | 1.52 (3) | 1.68 (3) |
| DPD64 variance | 0.68 (0) | 0.79 (0) | 1.57 (3) | 1.61 (3) | 1.73 (3) |
| DPD64 fourth | 0.65 (0) | 0.81 (0) | 1.33 (2) | 1.59 (3) | 1.79 (3) |
| DPD64 slope | 0.85 (0) | 0.86 (0) | 1.47 (3) | 1.73 (3) | 2.03 (3) |
| Decimal sum | 0.53 (0) | 0.56 (0) | 1.23 (2) | 1.25 (2) | 1.55 (3) |
| Decimal dot | 0.68 (0) | 0.78 (0) | 1.24 (3) | 1.45 (3) | 1.70 (3) |
| Rational sum | 0.65 (0) | 0.79 (0) | 1.55 (3) | 1.91 (3) | 1.98 (3) |
| Rational dot | 0.77 (0) | 0.91 (0) | 1.78 (3) | 2.22 (3) | 2.51 (3) |

At 4,096 rows or fewer a single chunk runs on the selected worker.
Pool dispatch cost outweighed any advantage in every run. At 8,192
rows Decimal sums and DPD64 fourth moments each favored the serial
loop once. At 16,384 rows only Decimal sums still varied in direction.
At 65,536 rows all nine operations favored Rayon in all three runs.
Even there, the ratio for rational dot products ranged from 2.07 to
3.29. The comparison gives sampled sizes on this host. Recheck the
worker count, chunk size and input distribution for each deployment.
