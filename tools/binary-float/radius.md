# Compact radii for finite binary balls

The [ball module](src/ball.rs) pairs a `Binary` midpoint with a
nonnegative `Mag` radius. A `ComplexBox` contains separate balls for
the real and imaginary coordinates. This experiment uses the lab's
finite arithmetic, with no special values or unbounded intervals.

## Upward bounds

A nonzero magnitude is m × 2ᵉ, with 2²⁹ ≤ m < 2³⁰. Leading exponents
e + 29 range from −65,536 to 65,536. Exact zero has a separate
encoding. Positive underflow rounds up to the minimum positive bound
and overflow returns `Error::Range`. A midpoint outside its narrower
leading exponent range after rounding still fails.

- Round an integer upward to 30 bits by ceiling division by a power
  of two and normalize a carry. For a midpoint, read at most the top
  two 32-bit words. If words were omitted, set the lowest retained
  bit before rounding. A nonzero canonical midpoint has an odd
  significand, so discarded words always contain a set bit. Two
  retained words supply at least 33 bits in that case.
- For addition, align the smaller magnitude with a ceiling shift.
  A gap of at least 30 bits contributes exactly one unit for a nonzero
  operand. A subsequent carry uses a coarser nested grid, on which
  rounding upward again gives the same bound as rounding once.
- For multiplication, form the exact 60-bit product and round upward.
  The radius operations use fixed-size integers without allocation.

For a rounded center of leading exponent h at p bits, use zero
error for an exact operation. Otherwise add 2^(h−p) for nearest
ties-to-even or 2^(h+1−p) for a directed mode. At a power of two
the spacing toward smaller magnitudes is no larger, so this remains
valid after a carry. This argument uses the absence of subnormals.

For a sum or difference add the input radii. For a product of balls
(x, r) and (y, s), bound variation about the exact product xy by
|x|s + |y|r + rs using upward operations throughout. Add the center
rounding error last. Complex products use ac − bd and ad + bc with
the corresponding real ball operations. Repeated inputs are treated
as independent, which can widen an enclosure.

The [rational tests](tests/ball.rs) check predecessor tightness, limb
boundaries through 8,192 bits, exponent limits, the smallest midpoint
spacing and the largest carry. They check each real endpoint pair and
each of 16 complex corner combinations for five rounding modes at nine
precisions. These formulas are affine in each independent coordinate
with the others fixed, so extrema over the input boxes occur at corners.

## Radius update comparison

The [host example](examples/radius_cost.rs) starts at one and multiplies
256 times by the positive interval 2047/2048 ± 2⁻⁴⁰. Each final ball
must contain the exact rational powers of both endpoints. The compact
recurrence must also reproduce the radius from the full ball operations.

Both implementations use the same nearest-even midpoint sequence,
the same local midpoint error bounds and the same order of three
multiplications and three additions. The comparison uses a second
`Binary` at the midpoint precision with every radius operation rounded
upward. Time only radius updates, including extraction of compact
midpoint magnitudes. Precompute the centers and local error terms.
The ratio of the final widths is the ratio of the radii. Compute its
excess over one in exact rationals before converting for display.

From `tools/binary-float`, run

```sh
cargo test --locked
cargo test --locked --example radius_cost
cargo build --release --locked --example radius_cost
target/release/examples/radius_cost --check
for run in 1 2 3
do
    taskset -c 4 target/release/examples/radius_cost > "target/radius-$run.csv"
done
```

Select an available CPU on other Linux hosts. Each sample times
complete chains for at least 30 ms of wall time. The table gives
nanoseconds per radius update, using the median of three process
medians. Each process takes nine samples per backend and alternates
their order. The [individual results](radius-results.csv) were
collected on a shared Linux x86-64 host with an AMD EPYC 9V74, rustc
1.101.0 and logical CPU 4.

The compact radius occupied eight bytes. Full bytes count the inline
`Binary` and the occupied 64-bit limbs of the final radius on this
host. They exclude spare capacity, allocator overhead and temporaries.
Excess is in parts per million relative to the full-precision width.

| Bits | Full bytes | Compact width | Excess ppm | Compact ns | Full ns |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 53 | 40 | 4.1115920607e-10 | 0.33624 | 32.5 | 475.5 |
| 128 | 48 | 4.1113305512e-10 | 0.50552 | 33.0 | 738.2 |
| 256 | 64 | 4.1113305468e-10 | 0.50446 | 36.2 | 714.6 |
| 512 | 96 | 4.1113305252e-10 | 0.49919 | 36.8 | 805.9 |
| 1024 | 160 | 4.1113304471e-10 | 0.48020 | 34.7 | 775.0 |
| 2048 | 288 | 4.1113301435e-10 | 0.40636 | 31.0 | 701.9 |
| 4096 | 544 | 4.1113298443e-10 | 0.33358 | 29.5 | 775.4 |
| 8192 | 1056 | 4.1113298443e-10 | 0.33358 | 28.4 | 762.2 |

In this chain the compact update cost less in each run and the excess
width stayed below 0.51 ppm. The measurements exclude the cost of
midpoint arithmetic. Other inputs, especially long chains with dependency
or cancellation, can give much wider bounds. The results do not predict
end-to-end speed or guarantee a maximum width for other workloads.
