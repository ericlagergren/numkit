# Decimal conversion at two binary widths

The [conversion example](examples/decimal.rs) compares the same values
at F = 32 on both word widths. It also gives the wider word 96 fractional
bits, preserving the narrower format's integer range. All conversions
round to nearest with ties to even.

For the 512 signed decimal inputs, moving from Q64.32 to Q128.32
reduces overflows from 141 to nine without changing the grid. Q128.96
keeps the 141 overflows but cuts the largest observed absolute error
from 1.16 × 10⁻¹⁰ to 6.29 × 10⁻³⁰. In the other direction, all six
formats have the same counts and maximum error because the inputs share
a common binary grid and the output always has ten decimal places.
These timings mix successful and failed conversions. The cost depends
on the input distribution and the machine.

## Inputs and checks

Each direction uses 512 values. The magnitudes are the same for all
formats. Signed inputs alternate signs in the ordinary cases and include
both signs of each boundary case. Unsigned inputs use the corresponding
positive magnitudes.

- **To Q** starts with `Fixed128<9>`. The batch includes zero, 10⁻⁹, and
  values at 2³¹, 2³², 2⁹⁵ and 2⁹⁶ and one decimal unit to either side.
  Ordinary values include multiples of 1/512, nonbinary fractions and
  values too large for the narrow integer range.
- **From Q** targets `Fixed64<10>`. Every input is an exact multiple of
  2⁻³², so the F = 96 formats shift the same raw inputs left by 64.
  Raw inputs include 2²¹ and 3 × 2²¹, halfway between decimal grid points
  with opposite retained parities. The example checks each tie's immediate
  neighbors and straddles the signed decimal range limits. The other
  inputs include multiples of 1/1024, small fractions and values at least
  2³⁰ in magnitude.

For a source raw integer a, source units per one S and destination units
per one D, the reference divides a × D by S in `BigInt`. It rounds the
signed quotient using the full remainder before checking the destination
integer range. The example verifies each raw result, `Range` error and
status. Inexact results must set both `INEXACT` and `ROUNDED`. For each
successful output b the reference checks 2 |a D − b S| ≤ S and reports
the largest |a D − b S| / (S D). Only the reported error uses floating
point. Overflow cases contribute to the timing but have no error value.

With scale nine, multiplying by 2³² or 2⁹⁶ leaves an odd denominator, so
no decimal input in that batch is an exact tie. A separate test uses
`Bid256` for the first two binary midpoints, both signs and perturbations
of `±10^−(F+2)`. It checks both signed and unsigned 128-bit results.

## Measurements

Each process verifies the 6,144 inputs, warms all 12 conversions, then
rotates their order over 12 rounds. Each timed loop converts its batch
64 times and consumes the result through `black_box`. The timer includes
loading inputs and returning results. Input construction, checking,
storage setup and printing are outside it. The [allocation counter](../noalloc/src/counter.rs)
must record zero calls inside every timed loop.

The table gives medians of ten process medians in nanoseconds per input
and the range across those process medians. Counts are per 512 inputs.

| Direction | Format | ns (min–max) | Exact | Rounded | Overflow | Max absolute error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| To Q | Q64.32 | 52.51 (46.10–170.05) | 123 | 248 | 141 | 1.16e-10 |
| To Q | Q128.32 | 54.12 (45.64–113.51) | 127 | 376 | 9 | 1.16e-10 |
| To Q | Q128.96 | 70.80 (62.07–187.81) | 123 | 248 | 141 | 6.29e-30 |
| To Q | UQ64.32 | 52.32 (44.24–56.17) | 124 | 252 | 136 | 1.16e-10 |
| To Q | UQ128.32 | 51.70 (45.78–56.56) | 128 | 380 | 4 | 1.16e-10 |
| To Q | UQ128.96 | 71.94 (67.05–129.99) | 124 | 252 | 136 | 6.29e-30 |
| From Q | Q64.32 | 38.93 (33.76–53.73) | 124 | 264 | 124 | 5e-11 |
| From Q | Q128.32 | 43.02 (37.28–55.54) | 124 | 264 | 124 | 5e-11 |
| From Q | Q128.96 | 45.19 (38.19–58.31) | 124 | 264 | 124 | 5e-11 |
| From Q | UQ64.32 | 36.85 (33.30–52.84) | 124 | 264 | 124 | 5e-11 |
| From Q | UQ128.32 | 45.34 (36.55–114.81) | 124 | 264 | 124 | 5e-11 |
| From Q | UQ128.96 | 46.58 (36.66–99.10) | 124 | 264 | 124 | 5e-11 |

The run used the default release profile (optimization level 3), Rust
1.100.1 and the standalone locked manifest on x86-64 Linux, with no
extra compiler flags. Each process ran on logical CPU 4 of a shared AMD
EPYC 9V74 host. The one-minute load averages at the start and end were
5.31 and 5.52. Other builds shared a four-CPU quota. The cgroup recorded
throttling in all 45 scheduling periods during the run. The wide ranges
make close timing differences inconclusive.

## Reproduction

The [summary script](summarize_decimal.py) with no arguments checks the recorded
[process medians](decimal.csv) and reproduces the table. To repeat the
experiment on Linux from the repository root, choose an available logical
CPU and run the following commands in Bash.

```sh
set -eu
manifest=tools/binary-fixed/Cargo.toml
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/tools/binary-fixed/target}"
export CARGO_BUILD_JOBS=1 CARGO_INCREMENTAL=0
cargo +1.100.1 test --release --locked --manifest-path "$manifest" --example decimal
cargo +1.100.1 build --release --locked --manifest-path "$manifest" --example decimal
cpu=4
for run in {1..10}; do
    taskset -c "$cpu" "$CARGO_TARGET_DIR/release/examples/decimal" "$run"
done > "$CARGO_TARGET_DIR/decimal.csv"
python3 -B tools/binary-fixed/summarize_decimal.py "$CARGO_TARGET_DIR/decimal.csv"
```
