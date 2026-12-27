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
contexts and moderate exponents. A general implementation would need
a fallback outside the BID64 range.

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
width was at most 2 × 10⁻¹⁵. These two families omit extreme exponents
and long chains of operations. The public methods keep full decimal
radii until those cases and the cost of a fallback have been measured.
