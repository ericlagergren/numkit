# Independent complex FFTs

The [comparison](examples/fft_crossover.rs) runs the same BID64 frames
through a serial loop and the [parallel adapter](README.md#independent-fft-frames).
Each call copies the immutable input and returns a fresh vector. Both paths
call `Complex::try_fft_with_scratch` in the same order within a frame.
Check both components of every bin bit for bit before measuring a row.
The `--check` option performs all 40 comparisons without timing.

From this directory, using the default target directory on Linux with
logical CPUs 0 through 2 available, run

```sh
cargo +1.94.0 test --locked
cargo +1.94.0 build --release --locked --example fft_crossover
driver=target/release/examples/fft_crossover
taskset -c 0,1,2 "$driver" --check
for run in 1 2 3
do
    taskset -c 0,1,2 "$driver" > "target/fft-$run.csv"
done
```

Each process warms a three-worker pool. Forward and inverse transforms
use the same deterministic complex input. The lengths 4 and 16 take the
radix-two path without scratch. Length 15 takes Bluestein's path with
64 complex elements per workspace. With `reuse=false` the serial loop
allocates one workspace per batch and Rayon allocates one per active
lane in a single buffer. With `reuse=true` both buffers are supplied
by the caller. In either case the serial workspace serves every frame.
The parallel method uses one workspace per lane, up to three, and
divides whole frames as evenly as possible among those lanes.

Each of 11 samples times both methods, alternating which runs first.
Each measurement includes execution, output allocation, copying and
destruction, plus the automatic scratch allocation when selected.
It excludes input generation, caller-scratch allocation, correctness
checks and pool construction. Divide total nanoseconds by the number
of calls, `floor(1024 / samples_per_batch)`. The CSV reports the
third, sixth and ninth ordered observations per method. A speedup above
one means the serial median took longer than the parallel median.

## Measurements

The [three runs](fft.csv) used rustc 1.94.0, Rayon 1.12.0 and the
release profile on a shared x86-64 Linux host with an AMD EPYC 9V74.
The process was pinned to logical CPUs 0–2 of five available. Other
jobs shared a four-CPU quota. Each cell gives the median of the three
ratios computed from the nanosecond columns, with the number of runs
favoring Rayon in parentheses. Columns give the frame count per batch.

| Direction | Length | Reuse scratch | 1 | 3 | 8 | 16 | 64 |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Forward | 4 | false | 0.97 (1) | 0.18 (0) | 0.31 (0) | 0.42 (0) | 0.74 (0) |
| Forward | 16 | false | 1.00 (2) | 0.55 (0) | 0.80 (1) | 1.13 (3) | 1.19 (3) |
| Forward | 15 | false | 1.04 (2) | 0.97 (1) | 1.33 (3) | 1.82 (3) | 1.94 (3) |
| Forward | 15 | true | 1.00 (2) | 1.21 (3) | 1.58 (3) | 1.37 (3) | 1.97 (3) |
| Inverse | 4 | false | 0.97 (0) | 0.17 (0) | 0.24 (0) | 0.55 (0) | 0.97 (0) |
| Inverse | 16 | false | 1.00 (2) | 0.58 (0) | 0.83 (1) | 1.08 (2) | 1.59 (3) |
| Inverse | 15 | false | 1.00 (1) | 1.28 (3) | 1.52 (3) | 1.46 (3) | 2.69 (3) |
| Inverse | 15 | true | 0.98 (0) | 1.31 (2) | 1.53 (3) | 1.97 (3) | 2.68 (3) |

Single-frame calls run serially on both paths. At length 4, dispatch
cost outweighed the savings even with 64 frames. At length 16, Rayon
won in both directions in all three runs at 64 frames. Bluestein does
substantially more work per frame. At length 15, all runs favored Rayon
at 8, 16 and 64 frames, with either scratch policy. Results varied
between runs, especially for small batches. Measure your own pool size,
transform length, format and machine before choosing a dispatch threshold.
