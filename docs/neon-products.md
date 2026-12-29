# Four-lane fixed-point products on AArch64

The [NEON kernel](../crates/numkit/src/interchange/neon/cent_kernel.rs)
builds only in unit tests on little-endian AArch64 with NEON enabled.
It multiplies two `Fixed32<2>` columns, rounding each product once to two
places with ties to even. Production dispatch is unchanged. Native ARM
measurements are pending. The [test harness](../crates/numkit/src/interchange/products.rs)
also exercises an [eight-lane AVX2 kernel](avx2-products.md) on x86-64.

## Exact quotient and rounding

A four-row block is eligible when all eight unsigned magnitudes fit in
16 bits. The absolute value of `i32::MIN` has bit 31 set after unsigned
reinterpretation and fails this check. The largest eligible product
is 65,535² = 4,294,836,225. It fits in an unsigned word.

For a product magnitude n, the output coefficient before rounding is
n/100. Set M = 1,374,389,535, so 100M = 2³⁷ + 28. A widening multiply
gives nM in fewer than 64 bits. The error in nM/2³⁷ above n/100 is

```text
28n / (100 × 2³⁷) < 28/3200 < 1/100.
```

Even when the remainder is 99 the approximation stays below the next
integer. Shifting the widened product right by 37 therefore gives the
exact floor q. Compute the remainder as n − 100q, increment above 50 or
at 50 with odd q, then restore the product sign. The largest rounded
magnitude is 42,948,362, safely inside the signed range.

A rejected block writes nothing before replaying that block with
`checked_mul` in row order. A short final block also runs scalar rows.
The first error retains its index in the full column and leaves the
failing slot and the entire suffix untouched.

## Correctness

The tests check every unsigned 16-bit magnitude against both 1 and
65,535, with both signs, using an independent signed 64-bit quotient and
remainder. Offset slices exercise all four word positions within a
16-byte boundary, lengths 0–16 and 63–79, and every first overflow
position. Whole backing arrays include sentinel rows before and after
the destination. Both the scalar loop and the public batch method are
checked against the same reference.

A separate test compares raw BID32 words and flags against const parsing
for direct [NEON scanner](neon-parser.md) hits and scalar fallback,
including negative zero, inexact rounding and a 1,024-zero prefix.
It converts the column exactly to fixed-point values, then multiplies
through all three paths.

On a Linux host with the Rust 1.94 AArch64 musl target and QEMU user
mode installed, run the functional checks with

```sh
CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_LINKER=rust-lld \
CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUNNER=qemu-aarch64 \
cargo +1.94.0 test --locked -p numkit --no-default-features --lib \
    --target aarch64-unknown-linux-musl interchange::neon::products
```

## Native timing

Use a little-endian AArch64 machine with NEON. Record CPU, OS,
`rustc +1.94.0 -Vv`, target flags and CPU affinity. Run the ignored
test alone in 20 fresh processes.

```sh
for i in $(seq 1 20); do
    cargo +1.94.0 test --locked --release -p numkit --no-default-features \
        --lib interchange::neon::products::paired -- --exact --ignored \
        --test-threads=1 --nocapture > "products-$i.log" || exit 1
done
```

Each process checks three paths on the same input and output shapes.
`scalar` calls the checked scalar operation per row, `batch` calls
`Fixed32::batch_mul` and `neon` tries the four-lane kernel.
Lengths 3 and 7 exercise a tail and one vector plus a tail. The 8, 9,
15 and 16 row controls also match the AVX2 experiment. At 1,025
rows the inputs are all eligible, exceed the bound every thirteenth
row, or exceed it on every row. Buffer construction, warmup and
verification happen outside the timed loop. Each sample lasts at least
10 ms. All six path orders run twice per corpus. Report paired ratios,
variability and the short and fallback controls separately. Emulated
runs establish correctness only.
