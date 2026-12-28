# Streaming finite impulse response filters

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
