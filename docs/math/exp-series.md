# Exact partial sums for exp(1)

At 16,384 digits, balanced binary splitting used 4,117 allocation calls
and 97,280 peak bytes in the [host probe](../../tools/noalloc/examples/exp_series.rs).
The sequential recurrence used 29,929 calls and 90,368 bytes. Both methods
gave the same endpoints at all six precisions. Sequential summation took
less time through 256 digits in this run.

## Reproduce

From the repository root, build the standalone host example. The optional
[reference check](../../tools/exp_series.py) uses python-flint 0.9.0.
Omit `--values` and the last command to print just the measurement table.

```sh
cargo build --manifest-path tools/noalloc/Cargo.toml --locked --release --features count --example exp_series
tools/noalloc/target/release/examples/exp_series --values 2>exp-series.values
python3 tools/exp_series.py <exp-series.values
```

For p significant digits, choose the first n with n! ≥ 10^(p+10).
Write Sₙ = Σₖ₌₀ⁿ 1/k!. The terms after Sₙ are each bounded by a
geometric sequence whose first term is 1/((n+1)n!) and whose ratio
is 1/(n+1). The tail is therefore below 1/(n n!) ≤ 10^−(p+10).

- Sequential summation starts with N₀ = D₀ = 1. Use Nₖ = k Nₖ₋₁ + 1
  and Dₖ = k Dₖ₋₁ to obtain Nₙ/Dₙ = Sₙ.
- [`Context::binary_split`](../../crates/numkit/src/decimal/series.rs)
  takes a = b = p = 1 and qₖ = max(1,k) in the factored series.
  Combining adjacent partial sums in pairs gives the same quotient.

Both use exact integer arithmetic up to the final division. Evaluate
twice at p+10 digits, rounding down and up respectively. Add 10^−(p+10)
to the upper endpoint with upward rounding. The probe checks that the
two implementations agree and that both endpoints round to one half-even
value at p digits. The independent check evaluates exp(1) with Arb at
p+40 digits and requires strict containment and less than half a unit
of error in the reported value.

## Measurements

One Linux x86-64 run on a shared AMD EPYC 9V74 host with Rust 1.101.0.
Each pair lists sequential followed by balanced. The counter measures
allocation and reallocation calls and peak additional live requested
heap bytes. It excludes stack, allocator metadata and the common search
for n. Times include the counter, both directed evaluations and the tail
addition. Each time is the median of nine samples, with 20 enclosures per
sample through 256 digits and one thereafter.

| Digits | n | Width | Allocation calls | Peak bytes | Median µs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 26 | 2e−25 | 0 / 0 | 0 / 0 | 2.28 / 6.73 |
| 64 | 56 | 2e−73 | 145 / 27 | 280 / 320 | 8.77 / 14.89 |
| 256 | 152 | 2e−265 | 725 / 81 | 960 / 1,088 | 39.64 / 46.41 |
| 1,024 | 463 | 2e−1033 | 2,593 / 269 | 4,128 / 4,568 | 229.80 / 145.98 |
| 4,096 | 1,498 | 2e−4105 | 8,803 / 1,027 | 21,024 / 22,768 | 3,292 / 663 |
| 16,384 | 5,019 | 2e−16393 | 29,929 / 4,117 | 90,368 / 97,280 | 71,856 / 13,481 |

Scheduling noise affects timing. In the last row the individual samples
spanned 49–82 ms and 8–32 ms respectively. Keep both paths available
for experiments. A production crossover needs measurements on the
actual target series, including argument reduction, coefficient growth
and the cost of proving the tail bound.
