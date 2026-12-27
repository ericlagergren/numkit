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

## Square roots, norms and fused products

The [ball kernels](src/ball/roots.rs) use `Context::sqrt`,
`Context::hypot` and `Context::mul_add` for a single midpoint rounding.
They add its local error as above. The radius calculation uses fixed-size
integers even for an 8,192-bit midpoint. A positive radius underflow
rounds up to 2⁻⁶⁵⁵³⁶. A radius overflow or an out-of-range final
midpoint returns `Error::Range`. A symmetric enclosure for a
nonnegative function may extend below zero.

### Square root

`x.sqrt(cx)` requires the entire input [m−r, m+r] to be nonnegative.
If any part is negative it returns `Error::Domain`. Handle an exact
zero radius separately. Otherwise, for a nonnegative midpoint m,
truncate m down to a compact value M × 2^e. This is the predecessor
of the upward conversion whenever its odd significand had more than
30 bits. Since r is representable on the same compact lattice,
r ≤ m exactly when r ≤ M × 2^e. This accepts contact at zero.

The largest distance from √m occurs at m−r by concavity. Bound it
without subtracting nearly equal roots, using

    √m − √(m−r) = r / (√m + √(m−r)).

Let L = M − ceil(r / 2^e), a nonnegative integer. Choose s = 29 or 30
so that e−s is even. A lower bound on the denominator in units of
2^((e−s)/2) is

    floor(√(M × 2^s)) + floor(√(L × 2^s)).

Both radicands fit in 60 bits. This sum is at least 2²⁹ and less than
2³¹. Shift the 30-bit radius significand left 31 places and divide by
the sum with ceiling. Rescale the result and round upward to a compact
bound. This also works at L = 0.

### Norm and absolute value

For `x.hypot(&y, cx)` the reverse triangle inequality bounds variation
by √(r²+s²), where r and s are the input radii. `ComplexBox::abs` uses
the same operation on the two coordinate balls. The bound covers the
whole rectangle, including edges and interior points closer to zero
than any corner.

For two nonzero radii, align the smaller squared significand upward
at the larger square's exponent. Each square fits in 60 bits, and
their sum fits in 61. Take the integer ceiling square root of that
sum. Rounding the sum upward first preserves the answer because any
integer candidate has an integer square. A carry moves the result
to a coarser nested grid. Rounding upward there gives the least
compact upper bound on the norm of the radii.

### Fused multiply-add

For `x.mul_add(&y, &z, cx)`, add the independent radius of z to the
product variation. The midpoint product may exceed the binary range
before cancellation with z. Only the fused midpoint is rounded.

The [exact tests](tests/ball/roots.rs) check square-root endpoints,
squared nearest and farthest distances on rectangles, all eight
fused corners, wide exponent gaps and overflow for all five rounding
modes. They also check 1,089 pairs of radii against exact squared
predecessors or zero, and the domain decision for 128 midpoints
strictly between adjacent compact values.

## Division and reciprocal

The [quotient kernel](src/ball/division.rs) supports `x.div(&y, cx)`
and `y.recip(cx)`. Let the independent input balls have midpoints x, y
and radii r, s. If |y| ≤ s, the divisor contains zero and the operation
returns `Error::DivisionByZero`, even for a zero numerator.

For a separated divisor use a positive lower bound g on |y|−s. Let q
be the exact midpoint quotient x/y, z its rounded value and E the
local error bound. Bound |q| by Q = |z| + E. For |u| ≤ r and |v| ≤ s,

    |(x+u)/(y+v) − q| = |u − qv| / |y+v| ≤ r/g + Qs/g.

The final radius includes E again to cover the distance from q to z.
For example, rounding 7/4 toward zero to one bit gives z = 1. Using
|z| alone in the variation term for the divisor 4 ± 3 would miss
the upper endpoint 7. A reciprocal uses the exact numerator 1 ± 0.

Truncate |y| to the compact grid as for square root. Subtract s with
downward rounding on that grid. A negative result proves containment
of zero, and a positive result gives g. If the result is zero, compare
the aligned integers and subtract exactly to distinguish contact
from a hidden positive gap. Truncate a positive difference to its
leading 30 bits. This is safe even when the gap lies below the
midpoint exponent range.

The ordinary radius path uses fixed-size integers. The exact gap
fallback may allocate. At that point the leading exponents differ
by at most one, with |y| the larger or equal magnitude. An 8,192-bit
midpoint and 30-bit radius then span at most 8,192 bits. Their lowest
possible aligned bit is at exponent −40,959, above the minimum
compact exponent −65,536. The tests include that extreme gap.

Evaluate r/g and Qs/g separately. A product of two 30-bit
significands shifted left one bit fits in 61 bits. Divide by the
positive 30-bit denominator with ceiling, retaining at least 30 bits
for a nonzero quotient, then rescale and round upward. This avoids
overflow in a sum formed before division. Positive underflow of a
radius term rounds up to the minimum bound. Overflow of a radius bound
or an out-of-range rounded midpoint returns `Error::Range`. The
[exact corner tests](tests/ball/division.rs) cover both denominator
signs, all five rounding modes, zero, near contact and range failures.

## Exponential and natural logarithm

The [transcendental kernels](src/ball/transcendental.rs) provide
`x.exp(cx, limit)` and `x.ln(cx, limit)`. They use the scalar grid budget
of 1–16,448 fractional bits for each required evaluation. An invalid
budget returns `Error::Precision`. An undecided scalar result or
direction returns `Ok(None)`. Successful results use the requested
rounded midpoint z and add its local error bound E to the variation
of the exact function. An out-of-range rounded midpoint or overflow
of a required bound returns `Error::Range`. As elsewhere, positive
radius underflow rounds up to the minimum compact value.

### Exponential

Let m be the input midpoint and r the radius. By convexity the larger
variation is exp(m+r) − exp(m). For 0 < r ≤ 1/2, use

    exp(m) (exp(r) − 1) ≤ (|z| + E) r / (1−r).

This follows by bounding the exponential series by the geometric
series. Use a compact lower bound on 1−r and a single scaled product
over this denominator. Tiny radii survive even when adding r to m
at the midpoint precision would lose all of r.

For r > 1/2 the variation is exp(m+r) (1−exp(−r)), at most
exp(m+r) min(r, 1). Upper-bound exp(m+r) by squaring an upper bound
on exp((m+r)/2). Round the argument upward at 64 bits and use a
second scalar exponential, upward at 30 bits, with the same limit.
This extra call may exhaust the budget even for m = 0. Halving
allows the output radius to use its wider exponent range.

A successful midpoint exponential requires |m| < 2¹⁵, so r ≥ 2¹⁷
puts the upper endpoint outside even the radius range. Otherwise
the exact alignment for m+r spans at most 40,976 bits before a
carry. If cancellation is possible near zero, |m| > 1/4 and its
lowest bit lies at or above exponent −8,193. Halving the nonzero
sum therefore keeps the argument within range.

### Logarithm

The entire input must be strictly positive. Return `Error::Domain`
if m−r ≤ 0, including contact at zero. Reuse the division gap test
before midpoint refinement. For a positive lower bound g on m−r,
concavity gives maximum variation

    ln(m) − ln(m−r) = ln(1 + r/(m−r)) ≤ ln(1 + r/g).

For a compact upper bound t on r/g, bound this by t. When t ≥ 1
with leading exponent h, also use (h+2) × 45/64 and take the
smaller bound. Indeed 1+t < 2^(h+2) and ln 2 < 7/10 < 45/64,
since the cubic Taylor sum for exp(7/10) already exceeds two.
The second bound limits overestimation near the open endpoint.
This operation requires only one scalar logarithm.

The [tests](tests/ball/transcendental.rs) check directed rounding,
tiny variations, exact center cases, hidden positive gaps, both
budget paths and range limits. With `--features system-libs`, they
transfer the endpoints as exact dyadics and compare the result
against MPFR rounded down at the lower endpoint and up at the upper
endpoint. The 19 cases span four midpoint precisions and all five
rounding modes for 380 enclosure checks.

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
