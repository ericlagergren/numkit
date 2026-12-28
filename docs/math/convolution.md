# Full linear convolution

Use [`Complex::try_convolve_with_scratch`](../../crates/numkit/src/fft/bluestein.rs)
with two nonempty slices of complex BID or DPD samples. For lengths
n and m provide exactly n + m − 1 output elements. For k from 0 to
n + m − 2 the mathematical result is

```text
y[k] = Σ a[i] b[j]     over 0 ≤ i < n and 0 ≤ j < m with i + j = k.
```

There is no conjugation or shift. For example, [1, 1] convolved
with [1, −1] gives [1, 0, −1]. For real data supply zero imaginary
components. Imaginary roundoff can remain in the result.

## Padding and storage

Let M be the smallest power of two at least n + m − 1.
Zero-pad each input to M samples, transform both, multiply the
spectra pointwise and take the normalized inverse FFT. This gives
a cyclic convolution of period M. Since every contributing i + j
is strictly below M, no term wraps around the end. Copy the first
n + m − 1 samples into the output.

`Complex::<T>::convolution_scratch_len(n, m)?` returns 2M complex
elements. The two buffers suffice for all three transforms and
pointwise products, with O(M log M) total arithmetic. Previous
scratch contents are ignored and any excess elements remain
untouched. With `alloc`, `Complex::try_convolve(a, b, output)`
reserves this workspace internally.

The padded length M must fit the scalar exactly. The lengths and
workspace byte size must fit the platform. Length and nonfinite
input checks precede mutation, as do the workspace checks. Output
is unchanged on every error. Arithmetic errors can change scratch.

## Rounding and range

Each FFT stage rounds at component precision. Pointwise complex
multiplication fuses each pair of products. The overall result is
approximate and cancellation can cause large relative errors.
Intermediate overflow is possible even with representable outputs.
For example, convolving [MAX, MAX] with [0, 0] has exact output
zero, but the first forward transform overflows at DC.

The [tests](../../crates/numkit/tests/convolution.rs) compare all
ten formats with direct exact sums of Gaussian integers, including
different input lengths, powers of two and non-power-of-two output
lengths, as well as an impulse, cancellation and range failures.

```sh
cargo test --locked -p numkit --no-default-features --test convolution
cargo test --locked -p numkit --features alloc --test convolution
```
