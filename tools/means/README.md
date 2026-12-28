# Time and heap use of decimal pairwise means

Compare the [three pairwise means](../../docs/math/means.md) at
matching precision. The same pairs are evaluated by `Fixed128<37>`,
`Fixed256<76>`, `Scaled128`, `Scaled256` and `Context`. The runtime
and context cases also cover inputs separated by 150 decimal places.

## Reproduce

Use GNU/Linux with Rust 1.94.0, Python 3.11 or later, a 64-bit C
`long` and `libmpfr.so.6`. Choose an available logical CPU. Run from
the repository root.

```sh
CPU=4 CARGO_BUILD_JOBS=1 CARGO_INCREMENTAL=0 bash tools/means/run.sh
python3 -B tools/means/summary.py
```

The [runner](run.sh) uses locked release builds with `alloc` enabled
and writes fresh samples to `${CARGO_TARGET_DIR:-target}/means`. It
also runs the [summary](summary.py) on those fresh samples. The second
command checks the [recorded samples](samples.csv). Both regenerate
the independent references. The summary requires complete sets of
matching reference fingerprints, operation counts and allocator data.

## Workload and checks

The [generator](references.py) makes 64 distinct six-place decimal
pairs x, y in [2.2, 2.5) and [4.4, 4.7). The wide case multiplies x
by 10^−150 and leaves y unchanged. This excludes fixed-scale cases
because the smaller input no longer fits on their grids. Inputs
are preconstructed with the given six places and optional 150-place
shift for `Scaled*` and `Decimal`. The fixed types pad the moderate
inputs to the declared scale.

Round each result to nearest, ties to even. Compute the two ends
of an independent enclosure using 2,048-bit MPFR. The geometric
mean uses a product and square root. The harmonic mean uses
2/(1/x + 1/y), reversing the rounding direction for the reciprocal
sum. The arithmetic-geometric mean uses MPFR's AGM directly.
Outward decimal conversion retains 500 significant digits at each
end. Both endpoints must round to the same decimal under libmpdec,
and the rounded value must lie strictly outside the enclosure.

The generator also checks that the selected 38- or 77-digit coefficient
fits and that an extra digit would exceed the corresponding signed word.
For moderate inputs the selected scale must agree with the fixed scale.
The [probe](probe.rs) checks each result and scale before measuring and
requires only `ROUNDED | INEXACT` on each batch of context operations.
There are 768 distinct reference projections and 1,920 result checks
per process. Parsing, preparation, warmup, validation and printing are
outside each measured loop. A context is reused within each case. The
loop consumes each result through `black_box` and drops it immediately.

Each of twelve separate timing processes rotates the case order,
reversing the order on alternate runs. It uses 8,192 calls for each
geometric and harmonic case and 128 calls for each arithmetic-geometric
case. The [allocation counter](../noalloc/src/counter.rs) runs in a
separate process with 128 calls per case. It reports allocator calls,
including reallocations, and peak **additional requested live heap
bytes** relative to the prepared inputs. The live byte count must
return to baseline. These counts exclude allocator overhead, stack
frames and the storage of prepared inputs. A zero count means the loop
used no heap allocations.

## Recorded results

The library was at `231d8a979` on x86-64 Linux, AMD EPYC 9V74,
with five visible logical CPUs and a cgroup quota of four CPU cores.
The probes ran on logical CPU 4 while other builds ran on other CPUs.
One-minute system load averages were 3.17 before and 3.06 after the run.
Rust 1.94.0 used LLVM 21.1.8, the Cargo release profile for the library
and `rustc -O` for both probes, without CPU-specific tuning.

Each timing is the median wall time in nanoseconds per call across
twelve runs. Parentheses give median absolute deviation as a percentage
of the median. The final two columns give mean allocator calls per
operation and peak additional bytes for `Context`. Every fixed and
runtime-scale case recorded zero allocator calls and zero extra bytes.

| Digits | Gap | Mean | Fixed | Scaled | Context | Calls | Bytes |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 38 | 0 | AGM | 20561.1 (9.7%) | 21919.5 (8.1%) | 8495.2 (6.5%) | 176.19 | 288 |
| 38 | 0 | geometric | 618.8 (14.1%) | 672.9 (14.6%) | 196.3 (12.6%) | 0.00 | 0 |
| 38 | 0 | harmonic | 360.3 (4.0%) | 284.9 (11.5%) | 183.6 (13.0%) | 0.00 | 0 |
| 38 | 150 | AGM | — | 52891.0 (8.4%) | 69888.9 (5.0%) | 1544.41 | 1336 |
| 38 | 150 | geometric | — | 557.8 (7.5%) | 178.0 (5.6%) | 0.00 | 0 |
| 38 | 150 | harmonic | — | 200.0 (6.3%) | 179.9 (5.2%) | 3.00 | 64 |
| 77 | 0 | AGM | 24988.5 (8.4%) | 25865.1 (8.6%) | 17362.7 (12.3%) | 389.81 | 616 |
| 77 | 0 | geometric | 683.8 (12.7%) | 590.4 (8.6%) | 1154.7 (14.8%) | 23.91 | 432 |
| 77 | 0 | harmonic | 264.3 (11.3%) | 277.7 (8.1%) | 376.5 (4.7%) | 3.00 | 88 |
| 77 | 150 | AGM | — | 53753.0 (9.0%) | 81826.9 (9.8%) | 1580.50 | 1672 |
| 77 | 150 | geometric | — | 590.2 (15.9%) | 1147.6 (18.7%) | 23.91 | 432 |
| 77 | 150 | harmonic | — | 184.1 (8.1%) | 214.8 (14.5%) | 3.00 | 96 |

For these inputs the context had the lowest median time for all three
means at 38 digits with equal scales. At 77 digits on the same inputs
the fixed and runtime-scale geometric and harmonic means had lower
medians. The AGM depended strongly on the gap. With equal scales the
context had the lowest median at both precisions. At a gap of 150,
`Scaled256` took 53.8 μs against 81.8 μs for the 77-digit context.
The context AGM starts its working grid at a width that includes the
gap. At that precision the gap increased the peak additional heap
from 616 to 1,672 bytes.

These comparisons cover prepared, positive, inexact cases and one
rounding mode. Changing the coefficient lengths, proportion of exact
results or exponent gaps may change the ordering. Timing noise was
substantial on this shared host. In particular the maximum relative
median absolute deviation was 18.7%. Use the full sample ranges in
the summary before interpreting small differences.
