# Direct arithmetic on decimal balls

Use these methods with `alloc` and a decimal `Context`. They return a
finite `Ball<Decimal>` or a conversion error. With center a and radius r,
the input covers every real number from a − r to a + r. A smaller
rounding error cannot remove uncertainty already present in the input.

For example, at eight significant digits, forming the endpoints of
10²⁰⁰ ± 10⁻²⁰⁰ rounds them far away from the center. Multiplying the
ball directly by the exact point 2 gives 2 × 10²⁰⁰ ± 2 × 10⁻²⁰⁰.
[The regression test](../crates/numkit/tests/ball_products.rs) checks
both exact endpoints and the 400 decimal orders of relative accuracy.

## Choose an operation

| Method | What the radius covers |
| --- | --- |
| `add_direct`, `sub_direct` | Both input radii and the error in the rounded sum or difference |
| `mul_direct` | Two linear terms, the product of the radii and the error in the center product |
| `fma_direct` | The product spread, addend radius and one center rounding after cancellation |
| `square_direct` | One variable squared, including zero when the ball crosses zero |
| `div_direct`, `recip_direct` | A quotient with a proven positive lower bound on the divisor magnitude |
| `sqrt_direct` | Principal square roots of a wholly nonnegative ball |

Use `square_direct` for the square of one variable. The product of two
independent draws from [−2, 3] can reach −6. A square cannot. Keep
an interval when a one-sided bound matters. A symmetric ball may
include values outside the true range, even with directed rounding.

The existing operators and `*_with` arithmetic continue to use outward
intervals followed by recentering. Either route can be narrower. The
direct methods normally round the center half-even and the radius upward.
For squares crossing zero and broad square roots starting at zero, both
the center and radius use the same upward-rounded half bound. Rounding
0.605 half-even to 0.60 at two digits would omit the upper square 1.21.
The kernels accumulate arithmetic conditions without changing the caller's
rounding mode or trap selection. Those conditions describe intermediate
calculations and cannot certify exactness of a particular unknown input.

## Why the bounds hold

For inputs a ± r and b ± s, write the perturbations as x and y. Expanding
(a + x)(b + y) leaves ay + bx + xy around ab. For a rounded center m,
the triangle inequality gives an error at most

    |a|s + |b|r + rs + |ab − m|.

The [sum and product kernels](../crates/numkit/src/ball/products.rs)
round each nonnegative bound upward. An inexact nearest result contributes
half a unit of the last place, rounded up to a full minimum quantum at
the subnormal floor. An exact center contributes zero. For a square
crossing zero, an upper bound h on (|a| + r)² / 2 gives the ball h ± h.

For a quotient centered at m, multiply the difference from m by the
divisor. Its absolute value is bounded by |a − mb| + r + |m|s. Divide
this upper bound by a positive lower bound on |b| − s. A true zero
divisor and a positive lower bound lost to underflow give different
errors. For a square root, factor x − m² as (√x − m)(√x + m). The
denominator √x + m needs a positive lower bound as well.

The [quotient and root kernels](../crates/numkit/src/ball/division.rs)
use directed residuals, wider intermediate exponents and up to four
guard digits. They recenter broad inputs using the extreme values.
[Tests](../crates/numkit/tests/ball_division.rs) check negative divisors,
near-zero denominators, roots at zero, subnormals and exponent limits.

## Compact radii

Use [`CompactBall`](../crates/numkit/src/ball/compact.rs) for a decimal
center and an 18-digit upper bound on its absolute error. The radius
occupies a `u64` coefficient and an `i64` exponent. It needs no allocation.
The center still uses arbitrary precision. The default `Ball<Decimal>`
keeps full precision for both components.

```rust
use numkit::{Ball, CompactBall, Context, Decimal};

let full = Ball::new(Decimal::from(3), Decimal::new(1, 410))?;
let x = CompactBall::try_from(full.clone())?;
assert!(Ball::from(x.clone()).contains_ball(&full));
let y = x.mul_direct(&x, &mut Context::new(50)?)?;
assert_eq!(y.center(), &Decimal::from(9));
assert!(y.radius() > Decimal::new(6, 410));
# Ok::<(), Box<dyn std::error::Error>>(())
```

`CompactBall::new` and `try_from` preserve the input center. Conversion
back to `Ball<Decimal>` is exact for the stored radius. Use `contains`
for exact point membership. The methods `add_direct`, `sub_direct`,
`mul_direct` and `fma_direct` use the center kernels and error allowances
above. The context controls the center only. Its flags report center
arithmetic. Even with an unlimited context, the radius rounds upward
independently.

### Compact division

`div_direct` encloses independent quotients of a ± r and b ± s.
`recip_direct` uses 1 ± 0 as the numerator. A divisor containing zero
raises `DIVISION_BY_ZERO` and returns `DivisionByZero`. A pole just
outside the divisor can still cause a range error.

For narrow divisors compute a half-even center m with error e bounding
|m − a/b|. For any input errors |u| ≤ r and |v| ≤ s,

```text
|(a+u)/(b+v) − a/b| = |u − (a/b)v| / |b+v|
                      ≤ (r + (|m|+e)s) / (|b|−s).
```

The final radius includes e as well. Only the center contributes
context flags. The numerator uses the upward operations described
below. To bound the denominator **down**, take the first 18 digits
of |b|, ignoring any unseen tail, and subtract s rounded up to the
same quantum. At the raw exponent floor fewer digits can suffice.
For integer coefficients n and d in the resulting radius quotient,
scale n by 10 raised to `18 + digits(d) − digits(n)`. The product has
at most 36 digits. Divide with ceiling and normalize upward. This
avoids expanding either number across a large exponent gap.

If s is positive and its adjusted exponent is at least that of b
minus one, use the [full decimal quotient](../crates/numkit/src/ball/division.rs)
on the stored inputs, then round its radius upward for storage. This
retains the distance to zero through long cancellation and allows
recentering. This path uses full decimal temporary bounds and can set
flags from those calculations. It retains their precision and range
limits, including the requirement for exact operations in an unlimited
context. [Tests](../crates/numkit/tests/compact_ball_division.rs)
compare both paths with rational endpoints and full decimal widths,
including gaps from the pole as small as 10⁻⁵⁰¹.

### Compact squares and square roots

[`square_direct` and `sqrt_direct`](../crates/numkit/src/ball/compact/roots.rs)
use compact radius updates for narrow inputs. For a square, use the
product formula unless a nonsingleton contains zero. In that case the
minimum is zero and half the maximum is (|a| + r)² / 2. Use the full
decimal square kernel to bound this half-width from above.

For roots, require a − r ≥ 0. Let m be the half-even square root of a
and let e bound its rounding error. A singleton needs only e. Otherwise
bound q = r/(m − e) upward. Rationalizing the difference of roots gives
√a − √(a − r) ≤ r/√a ≤ q. For x in the input,

```text
|√x − m| ≤ e + r/(√x + √a) ≤ e + (r/(m − e − q/2))/2.
```

Both divisions reuse the compact quotient bound. Round q/2 and e + q/2
upward. For each subtraction a − r, m − e and m − (e + q/2), use the
full decimal root kernel if the subtrahend is positive and its adjusted
exponent is within one decade of the minuend's or larger. This proves
positive clearance and the required alignment at both divisions, even
at the raw exponent floor. A nonsingleton also uses the full kernel if
m rounds to zero. The fallback retains the full kernel's limits and flags.

When the exact image starts at zero, the full square or root bound h ± h
can need more than 18 digits. Round h up for storage, increasing the center
to match the compact radius. This keeps the lower endpoint at zero and
can only raise the upper endpoint. A center that cannot represent the new
half-width produces a range error. The [tests](../crates/numkit/tests/compact_ball_roots.rs)
check both endpoints by exact rational squaring, and exercise precision
one, clamping, signed zeros, underflow and center overflow.

### How the upper bound is maintained

- For a coefficient larger than `u128`, take the two most significant
  base-10¹⁹ words as an integer P. If k words remain, the coefficient
  is strictly less than (P + 1) × 10¹⁹ᵏ. This bound costs constant work.
  It can add one extra radius unit when all omitted digits are zero.
- Round upward to 18 significant digits. Use the same rule for the
  center magnitudes in the product bound. A product of coefficients
  fits in 36 digits, so the full integer product fits in `u128`.
- For a sum, align at the coarser exponent and round the smaller term
  upward. A positive term more than 17 places below that exponent adds
  one unit. Even a distant center error therefore contributes to the
  radius without allocating zeros across the gap.
- The raw exponent has the same limits as `Decimal::from_parts`. The
  minimum positive radius is 10 raised to −(`MAX_EXPONENT` +
  `Context::MAX_PRECISION`). Use fewer digits at that floor and round smaller
  positive values up to this minimum. A magnitude or bound that would
  overflow returns `ConversionError::Range`.

The [tests](../crates/numkit/tests/compact_ball.rs) compare exact
rational corners, check 18-digit ceiling calculations independently
and exercise exponent limits, subnormal centers and cancellation.

## Reproduce the comparison

Run from the repository root.

```sh
cargo test --locked --features alloc --test ball_products --test ball_division
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --features count --example ball_cost
```

The [single-threaded probe](../tools/noalloc/examples/ball_cost.rs)
checks containment against exact rational corners before timing each
path. For roots it squares the bounds and checks their signs. The
endpoint path includes reconstruction of the ball. The CSV gives full
width (twice the radius), allocation calls per operation, incremental
peak requested bytes and the minimum, median and maximum nanoseconds per
operation over nine batches. Inputs, witness construction and formatting
are outside the timed region. Timing includes the counting allocator overhead.
Each batch runs 100 operations through
100 digits and 10 at 1,000 digits.

The dense inputs use repeating 7s and 3s in their centers and repeating
1s and 2s in their radii, with digit counts tied to precision. The
narrow inputs are 10⁶⁰ ± 10⁻⁶⁰ and 3 ± 10⁻⁷⁰. The fused addend cancels
the exact center product in each case. An additional signed FMA uses
the negated first dense center, the second dense center and an addend
center of 1 followed by a decimal point and repeating 9s. Their radii
are 10⁻³⁰, 10⁻⁴⁰ and 9 × 10⁻³¹, respectively.

For products and fused multiply-adds, three additional paths try
upward-rounded BID64, BID128 and BID256 radii with 16, 34 and 70 digits.
The center stays in Decimal. For inputs x ± r, y ± s and addend z ± t,
round the magnitudes |x|, |y| and all radii up to the selected format.
Form |x|s + |y|r with a fused sum of products, then add rs with a fused
multiply-add. For an FMA add t. Round upward at every step. A fresh
half-even context computes xy or xy + z with one final rounding. On an
inexact center, add half a unit in its last place to the radius, also
rounding that allowance and the sum upward. All test centers stay in
the normal Decimal range or are exact zeros.

The timings include conversion of the magnitudes, radii and center
allowance to the bounded format and conversion of the radius back to
Decimal. The single-operation cases use moderate exponents. The chain
experiment below tests two fallback rules at extreme exponents.
The `compact-18` and `compact-9` single-product rows include cloning the
two borrowed full inputs, packing, multiplication and exact expansion.
This charges conversion on every product. Chains amortize that cost.

## Sample measurements

The table shows fixed-precision measurements on shared x86-64 Linux
(AMD EPYC 9V74, rustc 1.101.0, release build) with the kernels at
`1d30117`. Widths here have six significant digits. The CSV reports
full widths. Times vary with load. These comparisons hold working
precision fixed, so the paths can achieve different widths.

| Inputs | Digits | Operation | Path | Full width | Calls | Peak bytes | Median ns |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| dense | 34 | Add | endpoints | 0.00666667 | 3 | 32 | 519 |
| dense | 34 | Add | direct | 0.00666667 | 0 | 0 | 60 |
| dense | 34 | Div | endpoints | 0.00611113 | 3 | 32 | 1782 |
| dense | 34 | Div | direct | 0.00612131 | 0 | 0 | 728 |
| dense | 34 | Sqrt | endpoints | 0.000833333 | 3 | 32 | 651 |
| dense | 34 | Sqrt | direct | 0.000833464 | 0 | 0 | 771 |
| dense | 34 | Mul | endpoints | 0.0108642 | 3 | 32 | 1511 |
| dense | 34 | Mul | direct | 0.0108691 | 0 | 0 | 331 |
| dense | 34 | Mul | bid64-radius | 0.0108691 | 0 | 0 | 239 |
| dense | 1000 | Mul | endpoints | 0.0108642 | 70 | 5984 | 33748 |
| dense | 1000 | Mul | direct | 0.0108691 | 19 | 5520 | 13113 |
| dense | 1000 | Mul | bid64-radius | 0.0108691 | 13 | 3392 | 3511 |
| narrow | 34 | Mul | endpoints | 8e+27 | 3 | 32 | 1199 |
| narrow | 34 | Mul | direct | 2.00000e-10 | 0 | 0 | 306 |
| narrow | 34 | Mul | bid64-radius | 2.00000e-10 | 0 | 0 | 127 |

On the narrow product, preserving the radius avoids moving endpoints
by whole units of the large center's last place. On the dense square
root, the endpoint path was both faster and narrower in this run.
Measure the operation and the input distribution of interest.

Across these ten product comparisons the compact experiment used 27%
to 92% of the direct product's median time. The relative increase in
width was at most 2 × 10⁻¹⁵.

## Product chains and extreme exponents

Run the [chain experiment](../tools/noalloc/examples/chains/mod.rs)
from the repository root.

```sh
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --features count --example ball_cost -- --chains
```

Each product uses the preceding output ball, including all radius
rounding. Start each step with a fresh half-even context so a previous
inexact flag cannot change the radius allowance. Before timing, the
probe checks all four exact rational products of the current endpoints
against the output bounds at **every** step. By induction this encloses
every product in the chain. The check permits wide bounds, so compare
the final widths as well.

The `direct` path uses a full decimal radius. Two paths attempt
the BID64 calculation, including conversion back to Decimal, then retry
the step with `mul_direct` on any range failure. The `retry-both` path
also retries on an underflow flag during a conversion or an arithmetic
operation. An exact subnormal alone does not trigger that rule. All
attempts count toward cost. The CSV gives the final full width, retries,
allocation calls, peak extra live bytes and elapsed nanoseconds per
**chain**. The median of nine runs includes an initial ball clone.
The `compact-18` path carries the fixed-size radius across steps
and includes the one-time conversion of the starting ball and factors.
The `compact-9` path does the same with a 30-bit decimal
significand. See [the comparison](#choosing-the-radius-precision).

The paths prefixed `bid128-` and `bid256-` apply the same two retry
rules as BID64. These include conversion at each step, with a fresh
context if a retry is needed.

At precisions 34 and 100 use 1,024 steps. At 1,000 digits use 128.
Write B(e) for 10ᵉ ± 10ᵉ⁻³⁸. The first three cases alternate two
factors with centers 1.0000777… and 1.0000333… filled out to the
working precision, each with radius 10⁻³⁸.

| Case | Start | What it exercises |
| --- | --- | --- |
| unit | B(0) | Long chains of conversions at ordinary magnitudes |
| tiny | B(−410) | A positive value below the smallest positive BID64 |
| huge | B(450) | A center above the largest finite BID64 |
| swing | B(410) | Alternate factors B(−220) and B(220), crossing the BID64 range repeatedly |

Four additional cases use eight steps at 34 digits. Two identity chains
check the final radius and retry count exactly. `floor128` starts at
1 ± 10⁻⁶¹⁷⁶ and `below128` at 1 ± 10⁻⁶¹⁷⁷. Both multiply by 1 ± 0.
The `tiny128` and `huge128` cases start at B(−6190) and B(6150) and use
the same factors as `unit`.

Sample medians from a shared x86-64 AMD EPYC 9V74 Linux host using
rustc 1.101.0 in release mode at the kernel revision `58c1db3`.
Widths below have six significant digits. Rerun for local timings.

| Case | Digits | Path | Full width | Retries | Calls | Peak bytes | Median ns |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| unit | 34 | direct | 1.05261E-30 | 0 | 0 | 0 | 398182 |
| unit | 34 | retry-overflow | 1.05261E-30 | 0 | 0 | 0 | 221214 |
| unit | 34 | retry-both | 1.05261E-30 | 0 | 0 | 0 | 221394 |
| tiny | 34 | direct | 1.05261E-440 | 0 | 0 | 0 | 396840 |
| tiny | 34 | retry-overflow | 6.14400E-395 | 0 | 0 | 0 | 398822 |
| tiny | 34 | retry-both | 1.05261E-440 | 1024 | 0 | 0 | 474527 |
| huge | 34 | direct | 1.05261E+420 | 0 | 0 | 0 | 392984 |
| huge | 34 | retry-overflow | 1.05261E+420 | 1024 | 0 | 0 | 474648 |
| huge | 34 | retry-both | 1.05261E+420 | 1024 | 0 | 0 | 504032 |
| swing | 34 | direct | 2.05000E+375 | 0 | 0 | 0 | 253163 |
| swing | 34 | retry-overflow | 2.05000E+375 | 512 | 0 | 0 | 243598 |
| swing | 34 | retry-both | 2.05000E+375 | 512 | 0 | 0 | 243197 |
| unit | 1000 | direct | 2.59827E-36 | 0 | 2422 | 6408 | 918789 |
| unit | 1000 | retry-overflow | 2.59827E-36 | 0 | 1147 | 3824 | 448128 |
| unit | 1000 | retry-both | 2.59827E-36 | 127 | 3809 | 6408 | 1384253 |

All 26,112 steps passed containment checks. Retrying on overflow
alone can still lose most of the information in a small radius. At
34 digits the tiny chain grew about 5.84 × 10⁴⁵ times as wide as the
full-radius result. Retrying on underflow restored its width at the
cost of a second calculation at every step.

The 1,000-digit unit chain shows why a fallback based on any underflow
can be expensive even for ordinary inputs. The center's half-ulp
allowance is tiny compared with the radius. Its conversion triggers
127 retries in 128 steps despite agreement in the displayed widths.
The wide exponent in `CompactBall` keeps these contributions in range
until they are rounded up against the larger radius.

## Compact radius measurements

The same chain probe checks all four corners for each of the 8,704
additional `compact-18` products. In three runs on shared x86-64 Linux
(AMD EPYC 9V74, rustc 1.100.1, release build), all checks passed.
The table reports the median of the three nine-batch medians for each
path. Each row compares the two paths at the same center precision.
Width is shown to six significant digits, where the two paths agreed.
The final column gives the increase in compact width divided by the
direct width, computed from the full CSV values.

| Case | Digits | Full width | Direct calls | Compact calls | Direct ns | Compact ns | Relative increase |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| unit | 34 | 1.05261E-30 | 0 | 0 | 436669 | 222967 | 5.57E-15 |
| tiny | 34 | 1.05261E-440 | 0 | 0 | 391962 | 223868 | 5.57E-15 |
| huge | 34 | 1.05261E+420 | 0 | 0 | 399573 | 223868 | 5.57E-15 |
| swing | 34 | 2.05000E+375 | 0 | 0 | 302186 | 168475 | 1.14E-15 |
| unit | 100 | 2.16988E-35 | 17400 | 2049 | 894640 | 398121 | 6.82E-15 |
| unit | 1000 | 2.59827E-36 | 2422 | 384 | 928532 | 422587 | 1.18E-15 |
| swing | 1000 | 2.58000E+374 | 1113 | 0 | 91458 | 21092 | 3.10E-16 |

Across the twelve case and precision combinations, the relative increase
remained below 7 × 10⁻¹⁵. The 1,000-digit unit chain used 4,672 peak
extra bytes on the compact path and 6,408 on the direct path. These
observations apply to the tested products. Other workloads can accumulate
more rounding error or spend most of their time in center arithmetic.

## Choosing the radius precision

For [V4](https://github.com/ericlagergren/numkit/issues/435), keep
`Ball<Decimal>` as the full-precision default and use the optimized
18-digit `CompactBall` for repeated products when its width suffices.
The [nine-digit experiment](../tools/noalloc/examples/chains/nine.rs)
saves space in a separate radius array. On the measured host it saves
**no space per ball**. Its worst relative width increase was about
10⁻⁵, compared with about 10⁻¹⁴ for 18 digits. It stays in the probe.

| Radius | Significand | Raw exponent | Radius bytes | Ball bytes |
| --- | --- | --- | ---: | ---: |
| `Decimal` | Context precision | Decimal range | 48 + limbs if promoted | 96 + promoted storage |
| `compact-18` | 18 digits in `u64` | `i64`, Decimal range | 16 | 64 |
| `compact-9` | 9 digits in `u32` | −(2³¹−1) through 2³¹−1 | 8 | 64 |
| [Arb magnitude](https://flintlib.org/doc/mag.html) | 30 binary bits | Arbitrary `fmpz` | 16 + promoted exponent | — |

These are x86-64 inline sizes. The decimal center takes 48 bytes with
16-byte alignment. The two compact paths store their radius between
steps. Neither retries nor allocates for the radius. A large center can
still allocate. Arb can promote the exponent, whereas both decimal
formats use a bounded exponent and report range errors on overflow.

### Why the shortcut rounds outward

Let D be 9 or 18 and write a positive normal bound as c × 10ᵉ with
10^(D−1) ≤ c < 10^D. For any integer n and positive integers u and v,

    ceil(ceil(n / u) / v) = ceil(n / (uv)).

Indeed, an integer k bounds the left side exactly when kv ≥ ceil(n/u),
equivalently kuv ≥ n. Thus two successive upward cuts give the same
bound as a single cut of their combined length.

1. Addition aligns the smaller exponent by ceiling division. At a gap
   of D or more the positive increment is exactly one. The aligned sum
   is below 2 × 10^D and can require only one more digit of rounding.
   The identity above also applies to the carry because the larger
   coefficient is already integral at the alignment quantum.
2. A normal product has 2D−1 or 2D digits. Compute it exactly in
   `u64` or `u128`, then divide upward by the **constant** 10^(D−1).
   The result lies between 10^(D−1) and 10^(D+1)−19 inclusive, since
   the largest input product is (10^D−1)². It fits in `u64` even for
   D = 18. The same final carry step used for a sum suffices. It cannot
   produce another carry. This removes the digit count and variable
   divisor on the common product path.
3. Zero stays exact. The 18-digit implementation uses its general cut
   for short products or when the first cut would be below the raw
   exponent floor. The probe's nine-digit format rounds any positive
   underflow to its least normal value, 10⁸ × 10^(−2147483647). Its
   exponent calculations widen to `i64` before addition. The sum of
   two legal Decimal exponents plus any cut also fits in `i64`.
4. The prefix bound above covers every conversion. Each operation on
   nonnegative upper bounds is monotone. Adding the independent center
   error to the three product terms therefore bounds the distance of
   **every** product from the rounded center by the triangle inequality.
   Input conversion preserves containment, so induction applies even
   when every step rounds. This proves containment for successful
   products, without a claim of a uniform relative width bound.

### Comparison with Arb

The [FLINT tool](../tools/ball_mag.c) replays the same decimal center
sequence. It receives exact fractions for the initial radius, absolute
centers, factor radius and center error. It rounds each input up at
128 binary bits, calls `arf_get_mag`, then uses `mag_mul`, two
`mag_addmul` calls and `mag_add`. At every step it checks conversion and
the entire spread against exact FLINT rationals using the previous
stored radius. It prints exact dyadic widths. This isolates magnitude
rounding from the choice of binary versus decimal midpoint. The replay
includes text I/O and rational checks and is used only for width and
storage comparisons.

Run with FLINT 3 headers and libraries installed for the optional replay.
The Rust probe has no FLINT dependency. The replay uses the twelve
original chains. The four additional BID128 cases run only in `--chains`
mode because their fractions exceed the replay tool’s input limit.

```sh
cargo test --locked --features alloc --test compact_ball
cargo test --release --locked --manifest-path tools/noalloc/Cargo.toml --features count --example ball_cost
cargo build --release --locked --manifest-path tools/noalloc/Cargo.toml --features count --example ball_cost
probe=tools/noalloc/target/release/examples/ball_cost
"$probe" --chains > chains.csv
cc -O2 tools/ball_mag.c -lflint -lgmp -o target/ball-mag
"$probe" --mag-input | target/ball-mag > mag.csv
```

Compute relative excess as (width / direct width) − 1 before rounding
the table values. For example, Python's `fractions.Fraction` parses both
the exact dyadic fractions in `mag.csv` and the decimal widths in
`chains.csv` without overflowing or underflowing at the extreme scales.
The reference library reported FLINT 3.1.0 and
`MAG_BITS=30`. All 8,704 Mag updates passed. The five Rust paths in
that comparison checked four exact rational corners at each of 43,520
transitions. Both fixed formats had zero retries in all twelve chains.

| Case | Digits | Compact 18 | Compact 9 | Arb Mag |
| --- | ---: | ---: | ---: | ---: |
| tiny | 34 | 5.57e−15 | 5.82e−6 | 2.83e−6 |
| huge | 34 | 5.57e−15 | 5.82e−6 | 2.84e−6 |
| swing | 34 | 1.14e−15 | 1.14e−6 | 1.69e−6 |
| unit | 100 | 6.82e−15 | 6.88e−6 | 3.02e−6 |
| unit | 1000 | 1.18e−15 | 1.21e−6 | 3.86e−7 |
| Maximum across all chains | | 6.82e−15 | 6.88e−6 | 3.09e−6 |

### Native x86-64 results

Shared AMD EPYC 9V74 Linux VM, pinned to one logical CPU, rustc 1.100.1.
The [native driver](../tools/kernels/README.md#application-workloads)
links this probe against release builds of both `7a38011c` and the
optimized library. I ran seven pairs, alternating order. Values are
medians of the seven nine-sample medians, in **microseconds per chain**.
Only the old 18-digit column uses the base library. All 60 rows kept
identical widths, retries, allocation counts and peaks between revisions.

| Case | Digits | Decimal | BID64 retry both | Old 18 | New 18 | Probe 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| unit | 34 | 411 | 233 | 223 | 129 | 133 |
| tiny | 34 | 410 | 482 | 226 | 129 | 133 |
| huge | 34 | 425 | 489 | 223 | 129 | 132 |
| swing | 34 | 247 | 244 | 170 | 88 | 66 |
| unit | 100 | 951 | 562 | 402 | 304 | 297 |
| unit | 1000 | 995 | 1462 | 462 | 450 | 426 |
| swing | 1000 | 92 | 32 | 21 | 11 | 8 |

For tiny at 34 digits the optimized compact medians spanned 128–134 µs,
a median paired speedup of 1.75× over the previous implementation.
All paths used zero heap allocations. At 1,000 digits the unit chain
spanned 413–489 µs with the optimized path. The 1.02× paired speedup
over the old compact path is small relative to this variation. Both
compact paths made 384 allocations and used 4,672 peak extra bytes,
compared with 2,422 calls and 6,408 bytes for Decimal and 3,809 calls
and 6,408 bytes for BID64 retrying both range conditions. At 100 digits
the unit chain fell from 17,400 calls and 736 bytes with Decimal to
2,049 calls and 296 bytes with either compact path.

For a single dense 1,000-digit product, including input conversion,
one nine-batch run measured 3.27 µs for 18 digits and 3.29 µs for nine
(7 calls, 4,240 peak bytes each). Direct Decimal took 12.65 µs
(19 calls, 5,520 bytes) and endpoints took 37.78 µs (34 calls,
5,984 bytes). The endpoints give a slightly narrower result here.
Rerun on the intended architecture before using these timings to choose
a representation.

### Native ARM64 results

The [native comparison for #646](https://github.com/ericlagergren/numkit/actions/runs/52148858256)
ran the same probe on an ARM Neoverse-N2 Linux runner using rustc 1.100.1.
Each cell is the median of nine samples in microseconds per chain, from
one run per revision. Widths, retry counts, inline sizes, allocation
counts and peak bytes agreed with x86-64 across all 60 cases.

| Case | Digits | Decimal | BID64 retry both | Old 18 | New 18 | Probe 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| unit | 34 | 380 | 204 | 280 | 181 | 131 |
| tiny | 34 | 380 | 459 | 280 | 181 | 131 |
| huge | 34 | 380 | 457 | 280 | 181 | 130 |
| swing | 34 | 246 | 243 | 213 | 104 | 77 |
| unit | 100 | 1133 | 616 | 457 | 351 | 331 |
| unit | 1000 | 1021 | 1524 | 451 | 441 | 435 |
| swing | 1000 | 131 | 131 | 27 | 13 | 10 |

The optimized 18-digit tiny chain took 180–188 µs, with a median
speedup of 1.54× over the old implementation. Nine digits saved a
further 28% of elapsed time here. That advantage shrank to about 1%
for the 1,000-digit unit chain. A workload that tolerates a few parts
per million of extra width may benefit from nine digits on this CPU.

The same workflow also ran on x86-64 Intel Xeon 6975P-C. Its tiny
34-digit median fell from 211 to 110 µs (1.92×). The ordinary
1,000-digit chain fell from 356 to 341 µs. The full Decimal medians
were 329 and 804 µs respectively. Here too all widths, retries and
allocation measurements agreed with the other hosts.

## Wider BID radius measurements

Before the nine-digit experiment, the commands above produced 245
single-operation rows and 128 chain rows per run with the wider paths
enabled. Each chain run checked 69,888 transitions and 279,552 exact
rational endpoint products outside the timed loops. This counts the direct, compact and six BID paths.

These measurements use the kernels at `e451764b`, Rust 1.94.0 in release
mode on a shared AMD EPYC 9V74 Linux runner. The probe ran on CPU 2 with
other jobs sharing the host quota. The time column gives the median of
three run medians in nanoseconds, with the smallest and largest of the
three in parentheses. Calls, peak bytes and widths agreed across runs.
The change in width is (measured width − direct width) / direct width,
computed before display rounding. A negative value is possible when the
BID radius has more digits than the center's working precision.

### Single operations including conversions

The signed FMA at 34 digits gave a direct width of 4.46677 × 10⁻³⁰.
The dense product at 1,000 digits gave 0.0108691. Times and allocation
counts are per operation.

| Input | Digits | Radius | Relative width change | Calls | Peak bytes | Median ns (range) |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Signed FMA | 34 | Direct | 0 | 0 | 0 | 487 (386–561) |
| Signed FMA | 34 | BID64 | 8.46E-16 | 0 | 0 | 413 (321–452) |
| Signed FMA | 34 | BID128 | 0 | 0 | 0 | 473 (394–524) |
| Signed FMA | 34 | BID256 | −5.47E-34 | 1 | 32 | 596 (455–685) |
| Dense product | 1000 | Direct | 0 | 19 | 5520 | 18330 (12663–22378) |
| Dense product | 1000 | BID64 | 1.12E-15 | 13 | 3392 | 5957 (3605–6286) |
| Dense product | 1000 | BID128 | 1.12E-33 | 13 | 3392 | 5887 (3678–6347) |
| Dense product | 1000 | BID256 | 1.12E-69 | 14 | 3392 | 6797 (3856–6967) |

### Chains including retries

The `unit` chain at 100 digits has 1,024 steps and direct width
2.16988 × 10⁻³⁵. The 1,000-digit version has 128 steps and direct
width 2.59827 × 10⁻³⁶. Both tables include conversion costs. Here
the BID paths retry on overflow or underflow, and measurements are
per whole chain.

| Digits | Radius | Relative width change | Retries | Calls | Peak bytes | Median ns (range) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 100 | Direct | 0 | 0 | 17400 | 736 | 1473472 (1403448–1557969) |
| 100 | Compact | 6.82E-15 | 0 | 2049 | 296 | 484491 (383398–546715) |
| 100 | BID64 | 6.09E-13 | 0 | 8188 | 216 | 798064 (753877–846036) |
| 100 | BID128 | 6.11E-31 | 0 | 8188 | 224 | 867238 (726656–1006127) |
| 100 | BID256 | 3.77E-67 | 0 | 10235 | 280 | 1143033 (802870–1304056) |
| 1000 | Direct | 0 | 0 | 2422 | 6408 | 1405690 (1357337–1484358) |
| 1000 | Compact | 1.18E-15 | 0 | 384 | 4672 | 608758 (587806–608788) |
| 1000 | BID64 | 9.47E-18 | 127 | 3809 | 6408 | 2068900 (2003371–2161760) |
| 1000 | BID128 | 1.07E-31 | 0 | 1147 | 3824 | 524912 (470699–765775) |
| 1000 | BID256 | 8.99E-68 | 0 | 1402 | 3864 | 518211 (498702–887388) |

The 1,000-digit chain illustrates how exponent range affects cost.
BID128 and BID256 retained the small center allowance without a retry.
The timing ranges overlap, so the ordering of the two medians offers
little guidance on choosing between them.

### Across the BID128 exponent boundary

Each entry gives the final full width and the number of retries in
parentheses. Both BID256 policies agreed and used zero retries.

| Case | Direct width | BID128 retry overflow | BID128 retry both | BID256 |
| --- | ---: | ---: | ---: | ---: |
| floor128 | 2E-6176 | 2E-6176 (0) | 2E-6176 (0) | 2E-6176 (0) |
| below128 | 2E-6177 | 2E-6176 (0) | 2E-6177 (8) | 2E-6177 (0) |
| tiny128 | 7.00128E-6223 | 4.8E-6175 (0) | 7.00128E-6223 (8) | 7.00128E-6223 (0) |
| huge128 | 7.00128E+6117 | 7.00128E+6117 (8) | 7.00128E+6117 (8) | 7.00128E+6117 (0) |

At the smallest positive BID128 value, exact subnormal conversion kept
the width. One decade lower, upward conversion widened it tenfold.
On `tiny128` the overflow-only path grew to about 6.86 × 10⁴⁷ times the
direct width. On `huge128` both BID128 policies retried every step.
Widening the radius format moves the boundary where these costs appear.
All three BID variants remain experiments in this probe.

## Square and square-root comparison near zero

The [host probe](../tools/noalloc/examples/roots/mod.rs) measures
conversion, arithmetic and any retries together. Every path starts with
the same `Ball<Decimal>` and returns that type. No stored radius format
or default changes. Run from the repository root with Rust 1.94.0.

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml --features count --example ball_cost
for i in 1 2 3
do
    taskset -c 4 "${CARGO_TARGET_DIR:-tools/noalloc/target}/release/examples/ball_cost" --roots > "roots-$i.csv"
done
python3 tools/noalloc/examples/roots/check.py roots-1.csv roots-2.csv roots-3.csv > summary.csv
```

Choose an available core on Linux or omit `taskset -c 4`. Each operation
uses a fresh half-even context at 1, 16, 34 or 100 significant digits
with the default exponent range. The CSV gives the original and output
coordinates, full width, allocation calls, peak additional live requested
bytes and nanoseconds per operation. Each row uses nine timed batches
of 32 operations. Input construction, exact checks and CSV output are
outside the timed loop.

* `Endpoints` constructs the result via outward interval operations.
* `Direct` uses the full decimal direct method.
* `Compact18` converts to `CompactBall`, invokes the corresponding
  direct method, then converts back. Its internal full-width cases are
  part of that method. If raising the input radius makes the lower
  endpoint negative for a valid square root, the probe records
  `RetryDomain` and retries the original decimal ball.
* `BidOverflow` and `BidBoth` test BID128 radius arithmetic. Both fall
  back to full decimal on nonfinite or overflowing BID calculations.
  The latter also retries on the underflow flag, which requires
  inexactness. An exact subnormal alone does not trigger it. The CSV
  marks these retries `RetryBid`. A converted radius larger than the
  radicand center gives `RetryDomain`.

### BID128 radius calculations

For a square away from zero reuse the product probe with the same
operand twice. It rounds all magnitudes up and includes the half-ulp
allowance for an inexact **nearest** decimal center. These nonzero
center products are normal at the tested decimal precisions. Use the
full direct square for nonsingletons containing zero. Also use the
full direct root for broad radicands, where the positive input radius
is within one decade of the center's leading position. Both selections
appear as `Broad`.

The root probe computes m = √a to nearest at p digits. An exact center
has zero displacement. Otherwise compute directed decimal bounds
L ≤ √a ≤ H at p + 4 digits and round max(m − L, H − m) upward to
BID128, including the cost of both directed evaluations. This gives
the displacement allowance e. For an exact center take L = m.
For a positive radius R rounded up to BID128, round L **down** to a
BID128 value d. For every exact input x in the original ball,

    |√x − √a| = |x − a| / (√x + √a) ≤ R/d ≤ q,
    √x + √a ≥ 2d − q.

Compute q upward and both operations forming 2d − q downward.
Require d and the final denominator to be positive before division.
Failure gives `Clearance` and a decimal retry. Add R/(2d − q) to e
with both operations rounded up. Singletons need only e. Every retry
uses the original decimal inputs and a fresh context.

The exact checks use rational endpoints from the original decimal
inputs. For a square include both squared endpoints and the interior
minimum when the input straddles zero. For a square root over [a,b],
check the returned [l,h] by h ≥ 0, h² ≥ b and either l ≤ 0 or l² ≤ a.
This avoids treating rounded square roots as reference values.

### Observations near zero

Three release runs on a shared AMD EPYC 9V74 Linux host used CPU 4,
Rust 1.94.0 and the kernels at `a49e6f986`. Each run checked 700
enclosures and 20 expected domain errors. The latter were untimed
square roots of 1 ± 2. The [CSV checker](../tools/noalloc/examples/roots/check.py)
repeated containment with Python fractions and verified agreement of
coordinates, widths, path selections, allocations and peak bytes.
Times below give the median of the three run medians and their range.
Widths are rounded to six significant digits.

At 34 digits, consider 1 ± r with r at and around the smallest positive
BID128 value. Each entry shows the full width.

| Operation | r | Direct | Compact18 | BidOverflow | BidBoth |
| --- | ---: | ---: | ---: | ---: | ---: |
| Square | 1E−6175 | 4E−6175 | 4E−6175 | 4.2E−6175 | 4E−6175 |
| Square | 1E−6176 | 4E−6176 | 4E−6176 | 6E−6176 | 4E−6176 |
| Square | 1E−6177 | 4E−6177 | 4E−6177 | 6E−6176 | 4E−6177 |
| Root | 1E−6175 | 1E−6175 | 1E−6175 | 1.2E−6175 | 1E−6175 |
| Root | 1E−6176 | 1E−6176 | 1E−6176 | 2E−6176 | 1E−6176 |
| Root | 1E−6177 | 1E−6177 | 1E−6177 | 2E−6176 | 1E−6177 |

`BidBoth` retried every row. Even for exact subnormal inputs the
positive r² term or a division can round upward to the next subnormal.
For 1E−6190 ± 1E−6230 the overflow-only square width was 4E−6176,
about 10^6244 times the direct width of 4E−12420. Its root required
a domain retry because rounding the input radius up crossed zero.

For the singleton 2E−12352, the root displacement alone tests the
radius floor. At 34 digits the direct width was 1.57139E−6210.
The compact half-ulp allowance gave 1E−6209. The overflow-only
prototype gave 2E−6176, while retrying on underflow restored the direct
width. In contrast, squaring this input was exact on all five paths.
The strict converter still retried when converting the center
magnitude for the square.

At 100 digits these root costs show the impact of retrying a completed
or partially completed calculation. The thin case is 4 ± 1E−80,
the floor case is 1 ± 1E−6176, and the contact case is
1E−6176 ± 1E−6176.

| Case | Path | Width | Calls | Peak bytes | Median ns (range) |
| --- | --- | ---: | ---: | ---: | ---: |
| Thin | Endpoints | 5E−81 | 86 | 600 | 2963 (2947–4544) |
| Thin | Direct | 5E−81 | 77 | 552 | 2715 (2708–4071) |
| Thin | Compact18 | 5E−81 | 27 | 256 | 1029 (1023–1473) |
| Thin | BidBoth | 5E−81 | 27 | 256 | 1078 (1078–1597) |
| Floor | Endpoints | 2E−99 | 90 | 560 | 4795 (3214–5321) |
| Floor | Direct | 1E−6176 | 81 | 512 | 4296 (2871–4690) |
| Floor | Compact18 | 1E−6176 | 27 | 256 | 1473 (1027–1634) |
| Floor | BidOverflow | 2E−6176 | 27 | 256 | 1795 (1202–2014) |
| Floor | BidBoth | 1E−6176 | 108 | 512 | 6128 (4060–6926) |
| Contact | Direct | 1.41421E−3088 | 38 | 416 | 2141 (1397–2343) |
| Contact | Compact18 | 1.41421E−3088 | 38 | 408 | 2488 (1591–2738) |

The same 100-digit cases gave the following square costs.

| Case | Path | Width | Calls | Peak bytes | Median ns (range) |
| --- | --- | ---: | ---: | ---: | ---: |
| Thin | Direct | 1.6E−79 | 2 | 96 | 200 (197–269) |
| Thin | Compact18 | 1.6E−79 | 0 | 0 | 227 (225–293) |
| Floor | Endpoints | 4E−99 | 20 | 400 | 1855 (1306–2112) |
| Floor | Direct | 4E−6176 | 3 | 160 | 344 (256–372) |
| Floor | Compact18 | 4E−6176 | 0 | 0 | 295 (227–311) |
| Floor | BidOverflow | 6E−6176 | 0 | 0 | 391 (316–425) |
| Floor | BidBoth | 4E−6176 | 3 | 160 | 812 (586–850) |
| Contact | Direct | 4E−12352 | 0 | 0 | 130 (127–158) |
| Contact | Compact18 | 4E−12352 | 0 | 0 | 471 (456–478) |

Both compact and direct kernels retained exact lower endpoints of
zero at contact. Two thin **positive gaps** in the input also matter.
In `gap18` and `gap34` the lower endpoints are 5E−19 and 5E−35.
Rounding the radius up to 18 digits made both lower endpoints
negative, causing eight compact root retries over four precisions.
At 34 radius digits only `gap34` required this retry.

These samples support explicit radius selection. The compact
representation saved work on some thin roots, paid for conversion on
contact, and sometimes required the original input to resolve the
domain. The fixed-exponent BID128 alternatives can lose substantial
accuracy or do extra work even with an exact output. The measured
tradeoffs and shared-host variability do not justify a default change.
