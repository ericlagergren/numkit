# Measure destination reuse

Compare a reusable `Decimal` with a warmed libmpdec destination.
Run from the repository root with Rust, a C compiler and a libmpdec 4
prefix containing `include/mpdecimal.h` and `lib/libmpdec.a`. Select a
free Linux CPU or omit `taskset`.

```sh
export MPD=/path/to/prefix
taskset -c 3 bash tools/destination/run.sh
python3 tools/destination/summary.py target/destination
```

[run.sh](run.sh) builds a timing executable and a separate allocation
counter. Use a fresh output directory for each configuration. The
[summary](summary.py) reads every `time-*.csv` and `counts.csv` there.

| Setting | Effect |
| --- | --- |
| `OUT` | Output directory, default `target/destination` |
| `RUNS` | Number of timing processes, default 5 |
| `TARGET` | Existing Cargo release directory built with `apd` |
| `BASELINE=1` | Overwrite a variable with the returned result, compatible with earlier revisions |
| `WIDE_ONLY=1` | Run only equal-width multiplication and division assignments |

```sh
WIDE_ONLY=1 RUNS=9 OUT=target/wide taskset -c 3 bash tools/destination/run.sh
python3 tools/destination/summary.py target/wide
```

## Read the results

Each process checks 256 pairs per case against libmpdec using total order,
including sign and quantum. Eight alternating rounds time whole batches
for at least 1 ms each. Report the median within processes and then across
processes. Timers include one C call per batch. Parsing, resets, checks and
serialization are outside. Allocation and reallocation counts include
temporaries and cover 256 operations.

| Case | Inputs and destination |
| --- | --- |
| Context | Warm one `Decimal` and one `mpd_t`. Use random signs, exponents −6 to 0 and precision equal to input width. Rounding drops five digits. FMA computes x × y + y. |
| Addition with exponent gap 5 | Two 34-digit operands at precision 40 for an exact sum, or 34 and 39 digits at precision 34 for unaligned input. |
| Assignment controls | Positive integers. Add, subtract and remainder use a smaller operand of equal width. Multiply by 3, divide by 7, add 1 or force growth with 1e−19. |
| Wide assignment | The same signed exponent-zero pairs for multiplication and division at 34, 100, 1,000 and 4,096 digits. |

Assignment changes each left operand once. Rust clones the original left
value and borrows the right. C restores the first input with `mpd_qcopy`
and aliases it as the destination. C may retain spare capacity across
resets. Rust cloning resets capacity to length. Both use half-even,
16 significant digits for division and ten million for other assignments.
`BASELINE` leaves the assignments and C implementation unchanged.

## Coefficient boundaries

[boundary.py](boundary.py) compares two release builds without libmpdec.
Build both with the same Rust toolchain, target, flags and features.
Run these commands from the repository root, setting `CANDIDATE` to the
second checkout.

```sh
cargo build --locked --release --lib --features apd
(cd "$CANDIDATE" && cargo build --locked --release --lib --features apd)
taskset -c 3 python3 tools/destination/boundary.py target/release \
    "$CANDIDATE/target/release" > boundary.csv
```

Each row reports allocation and reallocation calls per 1,000 warmed
iterations, median nanoseconds per iteration, median paired time change
(positive means slower), and the number of slower trials out of 12.
The driver alternates run order and counts allocations in separate binaries.
Each timing sample doubles its iteration count until at least 8 ms elapse.

* `assign` adds one and subtracts one from the same value. `below` and
  `recovered` both start at `u128::MAX - 2`. Only the latter previously
  overflowed. It starts at `u128::MAX`, adds one and subtracts three
  before timing. Neither timed loop overflows. `above` starts at
  `u128::MAX + 2`. `57digits` crosses into
  a fourth limb. The probes preserve the original operand because cloning
  may discard a retained buffer.
* `burst` adds one, subtracts two and adds one, testing a single native
  operation between overflows. `jump` adds and subtracts 10⁵⁷ at `u128::MAX`.
  `cross-both` makes the same jump from 10³⁸ − 1, below the three-limb range.
* `add-sub-into` alternates the two sides of the native boundary in one
  destination. `add-sub-separate` keeps a destination for each width
  at precisions 60 and 71, on opposite sides of the 70-digit kernel limit.
  `mul-div` doubles the maximum native value and halves it at
  precision 60. The scratch case keeps both destinations and scratch alive.
  Division assignment would round to 16 digits and change the next input.
  The separate scratch rows at precisions 60 and 71 distinguish temporary
  allocations in the short product kernel from those in division.
* `clone-from` and `round-into` alternate between the first promoted
  coefficient and the largest native one in the same destination.
  `round-separate` uses a different destination for each width.
  `assign-gap` adds and subtracts one at scale six. `add-remainder`
  adds 10⁵⁷ to 12345 and takes the remainder modulo 10⁵⁷.
* `quantize` appends and removes a fractional zero at `u128::MAX`.
  `quantize-reduce` uses reduction for the second step. `next-pair`
  walks to the next number and back at precision 39.
* `-fresh` uses 16- and 11-digit coefficients with scale 4 at precision
  34. The product fits in a native coefficient. Division requires rounding.
  `div-exact` halves the first operand and `add-gap` adds 1.37.
* Other rows time one operation, including dropping its result. `small` is
  12345, `large` has 100 digits and the three `-34` cases use precision 34.
