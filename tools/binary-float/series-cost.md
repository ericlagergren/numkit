# Directed evaluation of finite Taylor sums

The [series example](examples/series_cost.rs) evaluates the polynomial

```text
P_n(x) = 1 + x + x²/2! + … + xⁿ/n!
```

at 1/4, 3/2, −3/2 and −4. The degrees are 32 and 128. This measures
enclosure of a **finite polynomial**. Approximating exp would also require
bounding the omitted tail.

## How the checks work

For each input, start with the interval [1, 1]. For k descending from
n to 1, replace y by 1 + (x y)/k. Round the product, quotient and sum
downwards for the lower endpoint and upwards for the upper endpoint.
For negative x, use the old upper endpoint for the lower product and
vice versa. Division by k and addition of one preserve order. All
inputs and integer factors are exactly representable at every tested
precision.

For an independent reference at x = q/4, sum the integers
qᵏ 4ⁿ⁻ᵏ (n!/k!) over k = 0 through n with common denominator 4ⁿ n!.
Convert each computed endpoint to an exact ratio. Check by integer
cross multiplication that the two endpoints enclose the exact sum.
Construct each numerator and denominator exactly in MPFR and use
one division with ties to even to round to p bits.

Start with w = p working bits in the binary lab and MPFR and
⌈0.30103 w⌉ decimal digits in numkit. Increase w by four bits until
both endpoints of every case from all three backends round to the same
p-bit result as the exact sum. The program aborts on a containment
failure, a nonfinite endpoint or an unresolved case after 64 extra
bits. The selected precision is shared across all four inputs and
backends for that degree and width.

## Reproduce

From `tools/binary-float`, run on a host with compatible GMP and MPFR
development files. Replace `system-libs` with `compare` to build the
bundled C libraries.

```sh
cargo test --locked --features system-libs --example series_cost
cargo build --locked --release --features system-libs --example series_cost
target/release/examples/series_cost --check
for run in 1 2 3
do
    taskset -c 4 target/release/examples/series_cost --cpu > "target/series-$run.csv"
done
```

Choose an available CPU on the measurement host. Each process reports
the median of nine samples per backend, rotating their order. Each
sample times full passes over the four inputs for at least 15 ms.
With `--cpu` this uses the calling thread's scheduled runtime from
Linux `/proc/thread-self/schedstat`. It first reads the counter before
the sample, checks it after 15 ms of wall time, then at intervals of at
least 5 ms until the thread has accumulated enough CPU time. Counter
reads and clock granularity contribute to measurement noise. Omit
`--cpu` to use wall time only on other platforms.

Divide by the number of evaluations to obtain
the time per enclosure, including both endpoints and result disposal.
The inputs, integer factors, grid selection, reference checks and
conversion to the final target are outside the timed loop.

## Results

The table reports **microseconds of thread CPU time per enclosure**,
taking the median of the three process medians. The [process results](series-results.csv)
use nanoseconds. The measurements used rustc 1.101.0 release builds
with Rug 1.31.0, system MPFR 4.2.2 and GMP 6.3.0 on a shared Linux
x86-64 guest running on AMD EPYC 9V74, pinned to logical CPU 4.
Initial wall times varied substantially with other work on the host.

| Degree | Target bits | Work bits | Work digits | Binary lab | Rug/MPFR | Decimal |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 24 | 40 | 13 | 17.62 | 8.08 | 13.34 |
| 32 | 53 | 65 | 20 | 20.88 | 6.76 | 11.35 |
| 32 | 128 | 144 | 44 | 21.74 | 10.92 | 23.28 |
| 32 | 256 | 268 | 81 | 25.22 | 16.16 | 31.33 |
| 32 | 512 | 528 | 159 | 25.48 | 22.54 | 30.35 |
| 32 | 1024 | 1036 | 312 | 28.65 | 39.90 | 35.67 |
| 128 | 24 | 40 | 13 | 68.92 | 28.48 | 57.50 |
| 128 | 53 | 69 | 21 | 101.72 | 24.92 | 60.03 |
| 128 | 128 | 140 | 43 | 101.06 | 62.47 | 137.86 |
| 128 | 256 | 268 | 81 | 106.05 | 77.47 | 143.05 |
| 128 | 512 | 528 | 159 | 121.22 | 109.30 | 161.32 |
| 128 | 1024 | 1040 | 314 | 122.80 | 148.04 | 199.69 |

All 48 exact targets resolved with 12 or 16 extra bits on the tested
four-bit grid. MPFR had the lowest median through 512 bits. At 1,024
bits the lab had the lowest median at both degrees, with overlapping
lab and MPFR ranges for degree 128. For that row the lab spanned
117.66–137.92 µs and MPFR spanned 128.05–153.79 µs. This workload
repeatedly multiplies by a short dyadic and divides by a small integer.
The costs of two full-width operands, tail bounds and the precision
search can differ substantially from these results.
