# Eight-lane fixed-point products on x86-64

This [AVX2 kernel](../crates/numkit/src/simd/cent_kernel.rs) is a unit-test
experiment. It uses the same [driver](../crates/numkit/src/interchange/products.rs),
scalar control and public `Fixed32<2>::batch_mul` control as the
[NEON comparison](neon-products.md). Production dispatch is unchanged.

## Arithmetic and fallbacks

The candidate checks AVX2 support once per column. Without AVX2 it
uses the scalar operation for the whole column. When all 16 input
magnitudes in an eight-row block fit in 16 bits, the products fit in
unsigned 32-bit lanes. A bit test on both sets of absolute values
rejects larger inputs, including the high bit left by `i32::MIN`.

The widening multiply uses every other lane. Two multiplies, one on the
even words and one on the odd words shifted down, implement the same
[exact division by 100](neon-products.md#exact-quotient-and-rounding).
The kernel interleaves the quotients, rounds ties to even and restores
each product sign. Rejected blocks and tails run the checked scalar
operation in order, preserving the index and output prefix on error.

## Correctness

Run the shared tests on an AVX2 host to cover the vector path.

```sh
cargo +1.94.0 test --locked --release -p numkit --no-default-features \
    --lib interchange::products
```

The tests compare 262,144 signed products with a signed 64-bit
reference. At all eight offsets modulo 32 bytes, they try each
possible first overflow and successful completion for lengths 0–16
and 63–79. Whole buffers must match, including the untouched suffix.
A separate BID32 test compares words and flags with const parsing,
then converts the column to cents and checks all three product paths.
The parser uses its own CPU selection and can choose VBMI2.

## Native timing

On Linux, choose an available logical CPU and run the ignored test in
20 fresh processes. It requires AVX2. Leave target features at the
generic x86-64 default for the first build.

```sh
cpu=3
mode=generic
for i in $(seq 1 20); do
    taskset -c "$cpu" cargo +1.94.0 test --locked --release -p numkit \
        --no-default-features --lib interchange::products::paired -- \
        --ignored --exact --nocapture --test-threads=1 > "$mode-$i.log" || exit 1
done
```

Repeat the loop on the same AVX2 host with `mode=global`,
`export RUSTFLAGS="-Ctarget-feature=+avx2"` and a separate
`CARGO_TARGET_DIR`. Run the correctness command in that environment
before timing. This enables AVX2 throughout the release build, including
both controls, so it changes more than just the feature check.

Each path runs on identical signed coefficients and separately allocated
output buffers. The scalar control calls `checked_mul` per row. The
public control calls `batch_mul` with ties to even. Each sample checks
the result, exposes the output buffer and lasts at least 10 ms. The
driver checks every coefficient before and after timing. Each process
runs all six path orders twice per corpus.

The first six lengths use eligible coefficients. At 1,025 rows, `full`
has 128 eligible blocks plus one tail row. In `mixed`, every thirteenth
multiplier starting at index zero is 65,536, rejecting 79 blocks.
In `wide`, every block is rejected. All results are representable.

## Results

Both runs used Rust 1.94.0 (LLVM 21.1.8), Linux 6.18.64, an AMD EPYC
9V74 KVM guest and logical CPU 3. In the generic build without
a global AVX2 flag, the compiled block loop contains
`vptest`, `vpmulld` and two `vpmuludq` instructions.

Times are nanoseconds per row. Each process contributes its median
over 12 samples. The table gives medians across 20 processes, with
median absolute deviations after ±. For ratios, divide times from the
same sample before taking medians. A ratio above 1 favors the AVX2
candidate. The range covers the 20 process medians for batch/AVX2.

### Generic x86-64

| Rows or corpus | Scalar | Batch | AVX2 | Scalar/AVX2 | Batch/AVX2 | Range |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 4.052 ± 0.555 | 13.604 ± 2.093 | 6.972 ± 1.587 | 0.654 | 1.834 ± 0.074 | 1.599–2.136 |
| 7 | 4.485 ± 0.643 | 5.510 ± 1.097 | 4.986 ± 0.923 | 0.792 | 1.106 ± 0.062 | 0.961–1.270 |
| 8 | 3.833 ± 0.477 | 3.477 ± 0.499 | 2.005 ± 0.427 | 2.019 | 1.870 ± 0.106 | 1.471–2.239 |
| 9 | 3.463 ± 0.259 | 6.454 ± 0.566 | 1.781 ± 0.180 | 1.852 | 3.435 ± 0.262 | 2.599–3.803 |
| 15 | 3.147 ± 0.086 | 3.724 ± 0.298 | 2.258 ± 0.157 | 1.403 | 1.565 ± 0.027 | 1.218–1.680 |
| 16 | 3.350 ± 0.419 | 3.133 ± 0.521 | 1.079 ± 0.124 | 2.997 | 2.639 ± 0.129 | 2.320–3.001 |
| full | 3.115 ± 0.274 | 3.138 ± 0.426 | 0.647 ± 0.040 | 4.711 | 4.537 ± 0.087 | 2.394–4.671 |
| mixed | 3.157 ± 0.374 | 3.331 ± 0.547 | 2.490 ± 0.325 | 1.297 | 1.242 ± 0.011 | 1.132–1.262 |
| wide | 3.473 ± 0.578 | 3.253 ± 0.530 | 3.758 ± 0.560 | 0.898 | 0.860 ± 0.013 | 0.802–0.926 |

### AVX2 enabled throughout the build

| Rows or corpus | Scalar | Batch | AVX2 | Scalar/AVX2 | Batch/AVX2 | Range |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 5.685 ± 1.219 | 15.280 ± 2.725 | 7.165 ± 0.988 | 0.777 | 2.128 ± 0.040 | 1.584–2.618 |
| 7 | 4.896 ± 0.450 | 6.691 ± 0.181 | 5.739 ± 0.525 | 0.859 | 1.169 ± 0.068 | 0.919–1.494 |
| 8 | 4.673 ± 0.466 | 4.683 ± 0.348 | 1.950 ± 0.132 | 2.441 | 2.334 ± 0.086 | 1.612–2.816 |
| 9 | 4.976 ± 0.546 | 8.494 ± 0.723 | 2.379 ± 0.134 | 2.088 | 3.608 ± 0.169 | 2.799–5.394 |
| 15 | 4.375 ± 0.863 | 4.952 ± 1.474 | 3.098 ± 0.523 | 1.443 | 1.548 ± 0.055 | 0.865–1.704 |
| 16 | 4.398 ± 0.397 | 3.984 ± 1.008 | 1.450 ± 0.122 | 3.199 | 2.794 ± 0.162 | 2.088–3.982 |
| full | 4.279 ± 0.596 | 4.011 ± 0.639 | 0.997 ± 0.114 | 4.144 | 3.999 ± 0.377 | 2.637–4.884 |
| mixed | 4.544 ± 1.243 | 4.073 ± 0.857 | 3.523 ± 0.930 | 1.265 | 1.162 ± 0.021 | 0.815–1.559 |
| wide | 4.343 ± 0.527 | 3.866 ± 0.391 | 4.910 ± 0.567 | 0.883 | 0.805 ± 0.014 | 0.761–1.016 |

At 1,025 eligible rows, all 20 process medians in each build favored the
candidate over the public batch operation. The gain shrank sharply
when 79 of 128 blocks fell back. With all blocks rejected, the public
batch method had the lower median time in both builds. At 3 and 7 rows,
the direct scalar loop was fastest by median paired ratio. The AVX2
wrapper takes its scalar tail on these inputs.

The one-minute load average at process launch ranged from 3.51 to 5.04
in the generic run and 5.49 to 6.95 in the second run. These sequential
runs on a shared virtual machine cannot isolate the cost of CPU feature
detection. The results cover one processor and one scale and rounding
rule. They leave the choice of production dispatch open.
