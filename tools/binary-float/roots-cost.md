# Binary root and fused arithmetic measurements

The [comparison program](examples/roots_cost.rs) constructs exact binary
operands at each width p. The lab and MPFR round to p significant bits
with ties to even. Before timing, the program checks that the two
results agree in value and in their ordering relative to the exact
answer. All 40 comparisons must pass to produce the complete table.

Let d = 2^(1 − p), x = 1 + d, y = 3/2 + d, h = 2^32768 and
l = x × 2^(−32768). The ordinary cases are √x, √(x² + y²) and
x × y − 1. The two large-gap cases use √(h² + l²) and l × l + h.
Both round to h from above, so the rounded value is strictly below
the exact answer. At 8,192 bits the aligned integer for the norm has
147,455 bits. The fused operation aligns 114,687 bits.

## Reproduce

Run from `tools/binary-float` with compatible GMP and MPFR development
files installed. Select an available CPU on other Linux hosts.

```sh
cargo test --locked --features system-libs --test roots
cargo build --locked --release --features system-libs --example roots_cost
taskset -c 4 target/release/examples/roots_cost > roots-results.csv
```

The [results](roots-results.csv) were collected on a shared x86-64
Linux host with an AMD EPYC 9V74, rustc 1.100.1, Rug 1.31.0, GMP 6.3.0
and MPFR 4.2.2. The process used logical CPU 4. For each row, alternate
backend order across seven samples. Repeat batches of operations until
each sample spans at least 10 ms. The CSV records batch size and median
nanoseconds per operation, including construction and disposal of each
result. Input conversion and validation happen before timing.

## Selected medians in nanoseconds

| Operation | Bits | Lab | MPFR via Rug |
| --- | ---: | ---: | ---: |
| sqrt | 53 | 645 | 54 |
| hypot | 53 | 533 | 198 |
| hypot with gap | 53 | 637 | 38 |
| mul_add | 53 | 150 | 53 |
| mul_add with gap | 53 | 458 | 68 |
| sqrt | 8,192 | 248,906 | 8,232 |
| hypot | 8,192 | 263,193 | 18,451 |
| hypot with gap | 8,192 | 255,251 | 38 |
| mul_add | 8,192 | 3,594 | 6,122 |
| mul_add with gap | 8,192 | 3,592 | 5,413 |

The lab uses integer Newton division for each root. At 8,192 bits both
lab norms took over 250 μs on these inputs. The largest difference
was the large-gap norm at 255,251 ns in the lab and 38 ns via MPFR.
The lab takes the full exact alignment path even when one input has
almost no influence on the rounded result. The fused comparison uses
sparse significands and does not characterize dense products.

These measurements describe the selected inputs on a shared host. CPU
frequency, scheduling and concurrent builds can affect the medians.
