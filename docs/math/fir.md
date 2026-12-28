# Streaming FIR and IIR filters

## Finite impulse response filters

[`Fir`](../../crates/numkit/src/reduction/fir.rs) accepts all 21 bounded
decimal formats. Borrow n finite taps and a mutable buffer with at least
n−1 elements of the same type. The filter uses the first n−1 slots as
a circular history. It ignores their initial contents and leaves any
extra slots untouched. One tap needs no history.

The first tap b[0] multiplies the newest input. Each successful push
immediately returns one output, with no extra processing delay. At
accepted sample t starting from zero, compute

```text
y[t] = round(Σⱼ b[j] x[t−j])    0 ≤ j ≤ min(t, n−1).
```

For example, taps [2, −1, 3] applied to samples [1, 2, −3] give
[2, 3, −5]. Push two explicit zeros to receive the remaining
contributions [9, −9]. To begin a separate stream, `reset()` forgets
all previous observations without clearing the borrowed storage.

## Rounding and state

`push(x)` rounds to nearest with ties to even. `push_round(x, mode)`
returns the value and flags for this output alone in any of the ten
modes. All observations, including signed zeros, contribute exact
products. Missing observations at startup contribute nothing. This
distinction can affect the preferred exponent and zero sign.

The preferred exponent is the least sum of the stored exponents of
the two factors in any observed pair. Fixed outputs retain their
declared scale. Runtime types use the same fitting and final flags as
bounded reductions. For an exact zero all-negative products give
negative zero where supported. Mixed signs yield negative zero only
under `Floor`.

- Empty taps give `ConversionError::Invalid`. A short history buffer
  gives `ConversionError::Range`. Construction never writes the buffer.
- A nonfinite coefficient or input gives `ConversionError::NonFinite`.
- Unrepresentable fixed, runtime-scale or .NET results give
  `ConversionError::Range`. An error never advances history.
- IEEE interchange overflow returns the mode's result and commits the
  finite input. Use `push_round` to inspect the overflow flag even
  when directed rounding gives a finite endpoint.

## Work and verification

The [integer reduction](../../crates/numkit/src/reduction/bins.rs)
splits each full product into signed base-10¹⁸ digits. A pair of
coefficients of at most 256 bits fits a 512-bit product. Aligning
after splitting keeps each digit below 10¹⁸, so a signed 128-bit
bin has room even for a 64-bit count of terms. The reduction tracks
both possible result signs until all cancellation is resolved.
Only the final projection rounds.

For k observed terms, a preliminary pass checks the signs and
preferred exponent. Each occupied 32-bin window takes another pass
over the k pairs. Empty exponent gaps are skipped. Each nonzero
product covers at most ten consecutive bins, crossing at most one
window boundary. This costs O(k) for nearby exponents and O(k²)
in the worst case of many widely separated terms. The filter uses
constant scratch beyond the borrowed tap and history arrays. There
is no heap allocation, including for decimal256.

The [tests](../../crates/numkit/tests/fir.rs) compare random fixed-point
signals to independent signed integer sums, including all ten modes and
halfway cases. Other tests compare against dense and sparse exact dot
products across exponent windows, exercise extreme scales and verify
history wrapping and error recovery.

```sh
cargo test --locked -p numkit --no-default-features --test fir
cargo test --locked -p numkit --features alloc --test fir
```

## Normalized recursive filters

[`Iir`](../../crates/numkit/src/reduction/fir.rs) implements direct form I
for the same 21 formats. Supply nonempty feedforward taps b[0] through
b[m] and feedback taps a[1] through a[n] in order of increasing delay.
The leading denominator coefficient a[0] is implicitly one. Normalize
coefficients before construction if needed. Each accepted input at t
immediately produces

```text
y[t] = round( Σⱼ b[j] x[t−j] − Σₖ a[k] y[t−k] )
         0 ≤ j ≤ min(t, m)     1 ≤ k ≤ min(t, n).
```

Both sums use one exact accumulator. Subtraction flips the product sign
inside the accumulator, even at a signed minimum. There is only one
final rounding. The returned value enters the feedback history,
including its sign and scale where supported.

Pass separate mutable buffers with at least m input slots and n output
slots. Extra slots remain untouched. Missing terms are omitted, so
`reset()` can forget both histories without clearing storage. Both
buffers are unchanged if a push fails. The constructor checks both
lengths and the finiteness of both tap arrays.

All the rounding and startup rules above apply, with one change for
IEEE overflow. `Iir` rejects **any** overflow with
`ConversionError::Range`, even for empty feedback or when directed
rounding would return a finite endpoint. Clamping without overflow
and rounded underflow are successful outputs. Their flags are available
from `push_round`. Exact cancellation or opposing zero signs may
produce positive zero after a negative zero sample.

The caller is responsible for stability. Quantization alone can sustain
a cycle. For example, at scale two with b[0] = 1 and a[1] = 0.50, an
initial input of 0.01 followed by zeros produces 0.01, −0.01, 0.01, …
with `HalfUp`. Ties to even give 0.01, 0, 0, … instead. In general
there is no finite number of trailing zeros that flushes an IIR filter.

The same work bounds apply with k counting observed products from
**both** histories and the current sample. The
[recursive filter tests](../../crates/numkit/tests/fir/iir.rs) use
independently rounded integer feedback, full-width cancellation and
overflow recovery.
