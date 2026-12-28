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

## Longer products

Repeat the same positive factor for 1,024 or 4,096 steps. The smallest
and largest products are (2047 × 2²⁹ ± 1)ⁿ in units of 2^(−40n).
[The long-chain example](examples/radius_cost/long.rs) checks both
enclosures on that integer grid before timing. A second implementation
[in Python](examples/radius_cost/check.py) uses integer shifts with
ties-to-even for each midpoint product and ceiling shifts for the
radii. It verifies containment and reproduces the width columns in
[all three runs](radius-chains.csv).

Use the build command above, then run from the same directory.

```sh
target/release/examples/radius_cost --long --check
for run in 1 2 3
do
    taskset -c 3 target/release/examples/radius_cost --long > "target/long-$run.csv"
done
awk 'NR==1{print "run," $0} FNR>1{print run "," $0}' \
    run=1 target/long-1.csv run=2 target/long-2.csv run=3 target/long-3.csv \
    > target/chains.csv
python3 examples/radius_cost/check.py < target/chains.csv
```

The first two ppm columns show excess width relative to the exact
product range. The third uses the full-precision width as the baseline
for the compact one. Each ratio is truncated to 10⁻¹² before conversion
to ppm. The four timings give nanoseconds per multiplication. The update
columns replay precomputed centers and local errors as above. The total
columns include computing the midpoint product and its local error each
time. Both versions of each chain must produce the same radius.

| Steps | Bits | Compact ppm | Full ppm | Gap ppm | Compact update | Full update | Compact total | Full total |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1024 | 53 | 80.3307 | 78.8703 | 1.4603 | 31.3 | 351.3 | 79.7 | 441.2 |
| 1024 | 128 | 2.1951 | 0.0005 | 2.1946 | 32.2 | 557.8 | 125.1 | 688.1 |
| 1024 | 256 | 2.1951 | 0.0005 | 2.1946 | 33.0 | 551.6 | 128.1 | 722.4 |
| 1024 | 512 | 2.1936 | 0.0005 | 2.1931 | 31.4 | 579.1 | 137.4 | 732.8 |
| 1024 | 1024 | 2.1905 | 0.0005 | 2.1900 | 34.0 | 698.1 | 161.2 | 824.5 |
| 1024 | 2048 | 2.1751 | 0.0005 | 2.1747 | 33.1 | 767.4 | 186.7 | 905.8 |
| 1024 | 4096 | 2.1045 | 0.0005 | 2.1041 | 31.5 | 847.0 | 191.9 | 1032.0 |
| 1024 | 8192 | 1.8835 | 0.0005 | 1.8830 | 32.8 | 1098.9 | 208.1 | 1452.0 |
| 4096 | 53 | 92.5792 | 86.7485 | 5.8301 | 33.3 | 384.7 | 93.6 | 479.0 |
| 4096 | 128 | 8.7889 | 0.0019 | 8.7870 | 32.6 | 566.2 | 128.2 | 664.2 |
| 4096 | 256 | 8.7854 | 0.0019 | 8.7835 | 32.3 | 549.0 | 127.7 | 678.4 |
| 4096 | 512 | 8.7889 | 0.0019 | 8.7870 | 33.6 | 599.5 | 146.6 | 773.6 |
| 4096 | 1024 | 8.7871 | 0.0019 | 8.7853 | 33.3 | 642.7 | 150.2 | 795.4 |
| 4096 | 2048 | 8.7837 | 0.0019 | 8.7818 | 47.7 | 762.8 | 189.4 | 968.1 |
| 4096 | 4096 | 8.7648 | 0.0019 | 8.7629 | 34.1 | 940.5 | 213.5 | 1177.6 |
| 4096 | 8192 | 8.7063 | 0.0019 | 8.7044 | 35.0 | 1319.9 | 304.3 | 1480.8 |

These runs used rustc 1.100.1 on logical CPU 3 of a shared Linux x86-64
AMD EPYC 9V74 host. Each process rotated the order of the four
measurements across nine samples of at least 30 ms per measurement,
timing whole chains. The table reports the median of three process
medians. Across the 64 timing cells the median spread between the
fastest and slowest process was 10% of that cell's median, with a
maximum of 56%. Small timing differences may be noise.

The compact radius cost less in these products, including the midpoint
work. At 128 bits the gap in width grew from 2.19 ppm to 8.79 ppm when
the number of factors quadrupled. At 53 bits even the full radius had
over 86 ppm of excess after 4,096 factors, illustrating the contribution
of midpoint roundoff. These figures describe this particular product
and do not bound other inputs or chain lengths.
