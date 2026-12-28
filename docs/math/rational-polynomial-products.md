# Exact rational polynomial multiplication

Run the [benchmark](../../crates/numkit/benches/rational_polynomial.rs)
from the workspace root. The second command checks the products and
skips the timing loops.

```sh
cargo bench --locked -p numkit --features alloc --bench rational_polynomial
cargo bench --locked -p numkit --features alloc --bench rational_polynomial -- --check
```

## Methods

The CSV gives median microseconds per complete product. All coefficient
vectors are in descending degree order.

| Column | Work measured |
| --- | --- |
| `schoolbook_us` | Rational schoolbook convolution, reducing during accumulation |
| `operator_us` | The public `&a * &b` with its normal packing and backend decisions |
| `integer_schoolbook_us` | Clear each input denominator, convolve integers by schoolbook and reduce each output |
| `karatsuba_us` | Same conversion and reduction with three recursive integer coefficient products per split |
| `packed_biguint_us` | Force signed Kronecker packing and multiply the two magnitudes with `num-bigint` |
| `packed_ntt_us` | Force the same packing and use numkit's three-prime NTT on the packed binary limbs |

The last four methods include computation of one least common denominator
per input, conversion to integers and reduction by the product of those
denominators at the end. The separate `clear_us` measures the first two
steps together for both inputs. It is already included in those four times.
Each forced packed product also measures the maximum coefficient lengths,
encodes signed slots and recovers the signed output coefficients.

The [coefficient Karatsuba](../../crates/numkit/benches/rational_polynomial/coefficients.rs)
splits at half the longer length rounded up. For a common split m,
compute L = a₀b₀ and H = a₁b₁. Accumulate L at offset 0,
(a₀ + a₁)(b₀ + b₁) − L − H at m, and H at 2m. It switches to schoolbook
if the shorter input has at most eight terms or no second part.
That leaf size is an experimental setting.

Both packed methods use the operator's [signed slots](../../crates/numkit/src/polynomial/rational/product/kronecker.rs).
If the largest absolute coefficients after clearing have bit lengths p
and q and the smaller input has k terms, each output magnitude is
strictly below k × 2^(p+q). A sign bit and ⌈log₂ k⌉ extra bits keep
the slots disjoint. The [forced transform](../../crates/numkit/benches/rational_polynomial/limbs.rs)
pads both magnitudes to the larger limb count w and uses transform
length next_power_of_two(2w). This measures the packed integer backend.
It includes the root table, transforms, reconstruction and carry pass.
It does not transform the rational coefficients directly. The ordinary
operator can select this same backend for large balanced inputs.

## Checks and workload

Before timing each pair, compare all coefficients on every route with
the rational schoolbook result. Additional differential checks cover
zero and constant inputs, both orders of unequal lengths, odd splits,
long zero runs and cancellation. Debug builds also skip timing.

The timed grid has 42 pairs. Each input has `terms` coefficients and
degree `terms − 1`. Signed numerators have `bits` bits before fraction
reduction. Integer inputs use denominator one. Mixed inputs cycle
through 3, 5, 7 and 11, so the common denominator divides 1,155.
The fixed generator seeds make each pair reproducible. Widely varying
denominator sizes, sparse inputs and unbalanced lengths can have very
different costs.

Each column uses a warmup to choose a batch of 1 to 64 products,
targeting about 500 microseconds. Each displayed timing is the median
of seven batches divided by its batch size. Input generation and
differential checks are outside the timed loops.

## Shared-runner measurements

The [42 measured pairs](rational-polynomial-products.csv) give the
median of three runs for each column. The benchmark ran on CPU 2 of
a shared x86-64 Linux runner with an AMD EPYC 9V74 and a four-CPU
quota. The build used Rust 1.94.0 and the workspace bench profile.
Other builds shared that quota. For example, on 512-term inputs with
320-bit integer coefficients the operator varied from 5.21 to 31.91 ms.
These measurements are too noisy for tuning dispatch thresholds.

Selected results in microseconds per product follow. The last four
columns include denominator clearing and output reduction.

| Inputs | Bits | Terms | Rational schoolbook | Operator | Integer schoolbook | Karatsuba | Packed BigUint | Packed NTT |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Integer | 8 | 16 | 4.68 | 5.86 | 11.67 | 10.01 | 6.28 | 9.20 |
| Integer | 8 | 128 | 305.23 | 61.21 | 602.13 | 293.65 | 52.90 | 74.00 |
| Mixed | 64 | 128 | 3054.13 | 163.71 | 1046.58 | 564.29 | 158.88 | 260.95 |
| Mixed | 64 | 512 | 50939.26 | 861.13 | 15758.86 | 6319.70 | 1050.66 | 1190.37 |
| Integer | 320 | 512 | 39159.45 | 11235.73 | 37067.93 | 12966.59 | 7195.04 | 3465.86 |
| Mixed | 320 | 512 | 147390.31 | 5246.22 | 38611.81 | 6706.38 | 3690.34 | 3957.49 |

Coefficient Karatsuba had lower medians than cleared integer schoolbook
on five of six 16-term pairs and all pairs with at least 32 terms.
The packed BigUint median was lower than the packed NTT median in
41 of 42 cases. The exception was the same 512-term integer pair
with high run-to-run variation.
