# numkit-rayon

This standalone crate adds parallel exact reductions and statistics to slices.
Use a path dependency on `integrations/rayon` and import `ParallelReduce`
for sums and dot products or `ParallelMoments` for bounded decimal statistics.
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

## Scheduling and failures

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

A chunk can hit a limit only when combined with earlier terms. If building
or merging it fails, the caller replays that chunk against the preceding
total to recover the first failing element and cause. `Error::Element` gives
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
