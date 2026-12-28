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

## Reproduce the original measurements

Run from `tools/binary-float` at revision `0f75d8cc` with compatible GMP
and MPFR development files installed. Select an available CPU on other
Linux hosts.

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

The original lab used integer Newton division for each root. At 8,192
bits both lab norms took over 250 μs on these inputs. The largest difference
was the large-gap norm at 255,251 ns in the lab and 38 ns via MPFR.
The lab took the full exact alignment path even when one input had
almost no influence on the rounded result. The fused comparison uses
sparse significands and does not characterize dense products.

These measurements describe the selected inputs on a shared host. CPU
frequency, scheduling and concurrent builds can affect the medians.

## Paired comparison after the norm shortcut

For the wide gap the [integer kernel](src/roots.rs) can prove that
the norm lies strictly above the larger operand and strictly below
the next higher grid point or midpoint. It then rounds directly from
that operand. The ordinary norm still uses aligned squares and integer
Newton iteration. The [original results](roots-results.csv) above
are the baseline implementation's single-process measurements.

For a fresh paired comparison on the same host and CPU 4, run the
unchanged comparison program from the original implementation
(`0f75d8cc`) and the updated version three times each. Both use the
same compiler, library versions and sampling rules described above.
For each run, verify all 40 values and directions, then retain both
norm rows per width. The [96 recorded rows](hypot-gap.csv) include
the MPFR measurements from each process. The table gives medians
of three process medians, in nanoseconds. The last two columns show
MPFR on the gap inputs alongside each build.

| Bits | Ordinary before | Ordinary after | Gap before | Gap after | MPFR before | MPFR after |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 212 | 218 | 435 | 34 | 28 | 28 |
| 53 | 352 | 310 | 565 | 33 | 29 | 27 |
| 64 | 959 | 988 | 1006 | 34 | 28 | 27 |
| 128 | 1294 | 1268 | 1252 | 48 | 27 | 28 |
| 256 | 1888 | 1901 | 1788 | 49 | 28 | 27 |
| 1024 | 7252 | 7234 | 7777 | 57 | 28 | 28 |
| 4096 | 88962 | 84898 | 86831 | 75 | 30 | 39 |
| 8192 | 272282 | 266279 | 276682 | 93 | 41 | 39 |

At 8,192 bits the three wide-gap lab results ranged from 265,175 to
321,964 ns before and from 93 to 97 ns after. Even with the shortcut
the lab explicitly constructs a p-bit grid coefficient and normalizes
it again. MPFR used 37–41 ns on this input. The ordinary norm ranged
from 262,342 to 286,095 ns before and from 262,986 to 272,932 ns after.
Small changes in those timings are within the variation seen here.
The shortcut only applies when the smaller magnitude cannot affect
the larger operand's half-step bit. The timings do not predict the
cost of other norms.

With both revisions available locally, build the original executable
as `before` and the current executable as `after` in the same directory
using the release command above. From that directory run

```sh
echo 'build,run,operation,bits,batch,lab_ns,mpfr_ns' > hypot-gap.csv
for run in 1 2 3
do
    order='before after'
    if test "$run" = 2; then order='after before'; fi
    for build in $order
    do
        taskset -c 4 "./$build" > "run-$build-$run.csv" || exit 1
        awk -v name="$build" -v n="$run" '/^hypot/ {print name "," n "," $0}' \
            "run-$build-$run.csv" >> hypot-gap.csv
    done
done
```
