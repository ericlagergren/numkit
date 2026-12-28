# Multidimensional decimal FFT

Use [`Complex::try_fftn_with_scratch`](../../crates/numkit/src/fft/axes.rs)
for a core-only transform over caller-owned memory. With `alloc`,
`Complex::try_fftn` reserves the same workspace internally. Both
transform complex BID or DPD samples in place, in row-major order.
A shape [a, b, c] maps coordinates (i, j, k) to (i × b + j) × c + k.
The output uses the same ordering and shape.

For positive axis lengths nᵢ, let N = ∏ nᵢ. The forward transform
sums over all input coordinates j for each output coordinate k.

```text
X[k] = Σⱼ x[j] exp(−2πi Σₐ jₐ kₐ / nₐ)
```

The inverse changes the sign and divides by N. The implementation
transforms from the last axis to the first. Each one-dimensional
inverse divides by its own axis length. No conversion of the total N
to a single decimal value is needed. Singleton axes have no effect.

## Strides and workspace

The stride s for an axis of length n equals the product of the lengths
that follow it. Each contiguous block of n × s samples contains s
independent transforms. In a block the samples at offsets c + j × s
for a fixed c from 0 through s−1 form a single transform of length n.
With s = 1 the row is already contiguous. With s > 1, gather that
column into a contiguous temporary row, transform it, then scatter
the result back to the same offsets. No two columns share an offset.

Let W(n) = [`Complex::fft_scratch_len(n)?`](../../crates/numkit/src/fft/bluestein.rs).
For each axis of length n > 1 use W(n) complex elements if contiguous
or n + W(n) if strided. `Complex::fftn_scratch_len(shape)?` returns
the largest of these requirements, or zero for a single point.
Scratch contents are ignored on entry and excess elements remain
untouched. For example, a 2 × 3 × 5 grid takes max(2, 3+16, 32) = 32
elements, while a 3 × 5 × 2 grid takes max(3+16, 5+32, 0) = 37.

For d axes this takes O(d + N + N log N) scalar work, with no
additional table of strides. All axis sizes must be supported by the
one-dimensional transform. The product and byte layouts of the grid
and workspace must fit the platform. Grid shape must be nonempty and
match the sample count. Samples must be finite. These checks and
workspace reservation precede all mutation.

Rotations, products and butterflies round at component precision.
Changing the axis order can change rounding. Cancellation can give
large relative errors. Overflow can occur even when the exact final
output fits. A failure during arithmetic may leave samples partially
transformed and scratch modified.

## Verification

The [reference generator](../../tools/fftn.py) computes each
multidimensional sum directly with exact rational phases and Acb
enclosures at 140 decimal digits. Both endpoints must round to the
same 100-place component. The [tests](../../crates/numkit/tests/fftn.rs)
compare all ten formats, both transform directions and both workspace
options, including two different orderings of a 30-point grid.

```sh
python3 -B tools/fftn.py > crates/numkit/tests/fftn.txt
cargo test --locked -p numkit --no-default-features --test fftn
cargo test --locked -p numkit --features alloc --test fftn
```
