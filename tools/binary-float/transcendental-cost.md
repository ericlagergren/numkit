# Comparing exp and ln at a common accuracy target

The [host example](examples/transcendental_cost.rs) compares the binary
lab, MPFR via Rug, and numkit's `Context::exp_certified` and
`Context::ln_certified`. Every input is exactly representable in all
three formats. Each operation runs on four inputs at each precision.

| Operation | Inputs |
| --- | --- |
| exp | −8, −1/8, 1, 7/2 |
| ln | 1/8, 1023/1024, 2, 17 |

## Accuracy check

At each target width p, round each MPFR result to p significant bits
with ties to even. Compare both the exact value and the direction
returned by the binary lab. For independent decimal references, compute
downward and upward MPFR bounds with p+96 significant bits. Require
both bounds to round to the same decimal under each tested mode.

Starting at ⌈0.30103 p⌉ decimal digits, choose the first precision d
where **both** directed decimal endpoints round back to the p-bit
target for **all eight** cases. The probe stops if it needs more than
eight additional digits. Compare the actual Decimal results with the
references at d digits under floor, ceiling and nearest ties-to-even.
Require exactly the rounded and inexact flags. This checks 72 binary
value/direction pairs and 216 decimal results.

The target is specific to these inputs. Matching the rounded result
can require extra decimal digits near a binary midpoint. The binary
lab allows 16,448 fractional work bits and 8,192 output bits. The
decimal kernels refine within [context and storage bounds](../../SUPPORT.md#working-storage).
A failed check or undecided rounding aborts the comparison.

## Reproduce

From `tools/binary-float`, use Rust, a host C toolchain, GMP and MPFR.
For bundled GMP and MPFR, substitute `compare` for `system-libs`.

```sh
cargo test --locked --features system-libs --example transcendental_cost
cargo build --locked --release --features system-libs --example transcendental_cost
target/release/examples/transcendental_cost --check
for run in 1 2 3
do
    taskset -c 4 target/release/examples/transcendental_cost > "target/run-$run.csv"
done
```

Select an available CPU in place of 4 on other Linux hosts. Each process
reports the median of nine samples per operation and backend, rotating
the backend order. Each sample times complete four-input passes for at
least 50 ms and divides elapsed wall time by the number of evaluations.
The timed calls include output construction and disposal. Inputs,
contexts, reference checks, grid selection and conversions are outside
the timed loops. This measures native nearest-rounding calls at the
chosen precisions.

## Measurements

The table reports **microseconds per evaluation** as the median of
three process medians. The [individual runs](transcendental-results.csv)
record nanoseconds per evaluation. The host was a shared Linux x86-64
VM on an AMD EPYC 9V74, with a quota of four CPUs and the benchmark
pinned to logical CPU 4. These release builds used rustc 1.101.0, Rug
1.31.0, system MPFR 4.2.2 and GMP 6.3.0.

| Target bits | Decimal digits | Operation | Binary lab | Rug/MPFR | Decimal |
| ---: | ---: | --- | ---: | ---: | ---: |
| 24 | 9 | exp | 2.18 | 0.61 | 2.96 |
| 24 | 9 | ln | 2.03 | 0.76 | 3.71 |
| 53 | 18 | exp | 3.10 | 0.82 | 4.22 |
| 53 | 18 | ln | 3.50 | 0.78 | 5.13 |
| 63 | 21 | exp | 3.56 | 0.84 | 4.17 |
| 63 | 21 | ln | 4.21 | 0.81 | 5.62 |
| 64 | 21 | exp | 3.85 | 0.89 | 4.11 |
| 64 | 21 | ln | 4.38 | 0.82 | 5.51 |
| 65 | 22 | exp | 3.53 | 0.82 | 4.15 |
| 65 | 22 | ln | 5.21 | 1.99 | 8.36 |
| 128 | 41 | exp | 7.43 | 1.40 | 7.92 |
| 128 | 41 | ln | 9.01 | 1.76 | 11.31 |
| 256 | 79 | exp | 10.81 | 1.96 | 11.02 |
| 256 | 79 | ln | 18.48 | 3.14 | 23.42 |
| 512 | 157 | exp | 21.84 | 3.93 | 26.37 |
| 512 | 157 | ln | 50.91 | 6.48 | 58.91 |
| 1024 | 310 | exp | 50.39 | 8.59 | 64.40 |
| 1024 | 310 | ln | 182.42 | 9.40 | 203.39 |

MPFR had the lowest median in every row. The gap between the two
Rust implementations depends on the inputs and target. For 256-bit
exp, their ranges overlap (10.48–11.50 µs for the lab, 10.42–11.03 µs
for Decimal). At 1,024 bits the lab's exp took 49.86–50.89 µs and
Decimal's took 62.83–64.98 µs. For the lab's ln at 512 bits one process
took almost twice as long as the other two. Repeat measurements on the
deployment host before using these differences in a backend decision.
These tests give no timing bound on cases requiring repeated refinement.
