# Decimal cosine and sine transforms

The [real-to-real transforms](../../crates/numkit/src/fft/cosine_sine.rs)
use real BID or DPD samples in place. `FftDirection::Forward` selects
type II and `FftDirection::Inverse` selects the normalized type-III
inverse. This matches SciPy's `dct`, `dst`, `idct` and `idst` with
`type=2` and `norm="backward"`. The allocating methods require `alloc`.

| Basis | Core with scratch | Allocating | Complex elements required |
| --- | --- | --- | --- |
| Cosine | `Complex::try_dct_with_scratch` | `Complex::try_dct` | `Complex::<T>::dct_scratch_len(n)?` |
| Sine | `Complex::try_dst_with_scratch` | `Complex::try_dst` | `Complex::<T>::dst_scratch_len(n)?` |

## Definitions

For a length n, index both samples and coefficients from zero to n−1.
Put θ = π/(2n). The forward transforms C and S are

```text
C[k] = 2 Σⱼ x[j] cos((2j+1) k θ)
S[k] = 2 Σⱼ x[j] sin((2j+1) (k+1) θ).
```

The normalized inverses are

```text
x[j] = C[0]/(2n) + (1/n) Σₖ₌₁ⁿ⁻¹ C[k] cos((2j+1) k θ)
x[j] = (−1)ʲ S[n−1]/(2n) + (1/n) Σₖ₌₀ⁿ⁻² S[k] sin((2j+1) (k+1) θ).
```

At length one either forward transform doubles the sample. The inverse
halves it. For a constant signal the cosine coefficients vanish except
at k = 0. For alternating equal magnitudes the sine coefficients vanish
except at k = n−1.

## Reduction to one FFT

Place the even-indexed samples in increasing order followed by the
odd-indexed samples in reverse order. Take the length-n complex FFT Z
of this real sequence. Set W[k] = exp(−ikθ) Z[k]. For j = 2r the FFT
position r gives phase −(4r+1)kθ after rotation. For j = 2r+1 the
position n−1−r gives phase (4r+3)kθ modulo a full turn. Taking twice
the real part in both cases gives the cosine formula above.

Since Z comes from real data, Z[n−k] = conj(Z[k]) for k > 0.
Thus W[n−k] = −i conj(W[k]), giving

```text
Z[0] = C[0]/2
Z[k] = exp(ikθ) (C[k] − i C[n−k])/2   for k > 0.
```

This covers k = n/2 for even n. The inverse FFT followed by reversing
the original permutation recovers the samples. The cosine identity
cos((2j+1)(n−1−k)θ) = (−1)ʲ sin((2j+1)(k+1)θ) gives the sine
transform by alternating the input signs and reversing the output.
The inverse reverses these two operations in order.

## Limits and checks

Each transform needs n complex elements for the reordered signal plus
[`Complex::<T>::fft_scratch_len(n)?`](../../crates/numkit/src/fft/bluestein.rs)
for the FFT. The cost is O(n log n) arithmetic plus O(n) rotations and
movement. Only the requested prefix of scratch is used. The allocating
methods reserve that space after checking the inputs.

The length must be positive and supported by the FFT, the phase
denominator 2n must fit the component exactly and the total workspace
must fit one allocation layout. For example the decimal32 FFT accepts
2²³, but the cosine and sine transforms reject this length because
2²⁴ needs eight significant digits. Length, short scratch and nonfinite
input errors precede mutation. A later error can modify scratch. Only
a successful transform changes the samples.

The rotations, scaled weights and FFT stages round at component
precision. The forward projection doubles both rotation weights
before fusing the products. The inverse halves both weights first.
This avoids an extra rounding of a tiny, unscaled projection or
overflow of an intermediate unhalved sum. Large finite inputs can
still overflow, tiny components can underflow and cancellation can
cause large relative errors. A round trip is approximate.

The [generator](../../tools/cosine_sine.py) encloses the four direct
sums in Arb at 140 digits, accepting a 100-place reference only when
the rounded integer is unique. The [tests](../../crates/numkit/tests/cosine_sine.rs)
compare all ten formats and both workspace paths, including prime
lengths, the central frequency in an even transform and both endpoints.

```sh
python3 -B tools/cosine_sine.py > crates/numkit/tests/cosine_sine.txt
cargo test --locked -p numkit --no-default-features --test cosine_sine
cargo test --locked -p numkit --features apd --test cosine_sine
```
