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
  `MAX_PRECISION`). Use fewer digits at that floor and round smaller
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
checks containment against exact rational corners before timing either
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
the exact center product in each case.

A third product path tries an upward-rounded BID64 radius. It includes
conversion of magnitudes, radii and center error to BID64 and conversion
of the result back to Decimal. This experiment uses fresh half-even
contexts. The single-operation cases use moderate exponents. The chain
experiment below tests two fallback rules at extreme exponents.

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
A fourth path, `compact-18`, carries the fixed-size radius across steps
and includes the one-time conversion of the starting ball and factors.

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
