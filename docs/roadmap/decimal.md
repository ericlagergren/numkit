# Decimal formats

[Roadmap](README.md) · [Current arithmetic](../../SUPPORT.md#operators-rounding-and-formats)

The [two encodings](../../crates/numkit/src/interchange/mod.rs) share arithmetic.
For equal-width mixed inputs, preserve the encoding on the left. Changes
to the native methods should retain checked, const and core-only callers.

## D1 · Engineering display

**Available.** All ten floating words have `engineering()`. It streams
exact text with an exponent divisible by three when needed. The
[engineering tests](../../crates/numkit/tests/engineering.rs) exercise padding, signed
zero and NaN diagnostics. Run them with `alloc` as well to compare the
format boundaries with `Decimal::to_engineering_string`.

## D2 · Native power and logarithm conditions

**Proposed after [N6](enclosures.md).** Add `pow_round` and
`log_base_round` with a result and `Status` for `InterchangeContext::record`.
Keep `try_pow_round` and `try_log_round` available. Specify GDA power and
IEEE logarithm rules separately, including signed zero, 0⁰, infinities,
NaN precedence, base restrictions and integer parity on negative bases.

Reuse exact roots, integer powers and powers of ten. Refine other results
within bounded storage. If the rounding remains uncertain, return quiet
NaN and `INSUFFICIENT_STORAGE`. Compare GDA vectors and all ten modes
with independently rounded directed MPFR bounds. Include bases adjacent
to one, cancellation, odd negative powers, subnormals, overflow, nested
traps and mixed encodings. Measure stack use and report unresolved cases.

## D3 · Rounding to an increment

**Available.** `checked_round_to_increment` supports fixed and runtime
scales, `Numeric` and `DotNetDecimal`. All ten BID and DPD words expose
`round_to_increment_round`, including mixed encodings of the same width.
Both `InterchangeContext` and `Context` have `round_to_increment`.

The step must be finite and positive. Half-even uses the parity of the
step count. At a step of 0.05, 1.025 rounds to 1.00 and 1.075 to 1.10.
`ZeroFiveUp` uses the units digit of the truncated count. For very large
quotients, [the shared kernel](../../crates/numkit/src/fixed/kernel.rs)
checks divisibility by modular reduction when no other multiple can fit.

Prefer the step's exponent and preserve the input sign, including a
signed zero where supported. The result can lose trailing zeros to fit.
Any further loss returns `ConversionError::Inexact` or
`ConversionError::Range` on fixed and runtime types. Floating operations
return quiet NaN with `INVALID_OPERATION` for an unrepresentable multiple,
an invalid step or an infinite input. NaNs propagate as in other arithmetic.
A changed value raises `INEXACT` and `ROUNDED`. Discarding only zeros
raises `ROUNDED`. Nonzero subnormal results raise `SUBNORMAL`.

Run `cargo test --locked --test runtime_increment --test decimal_increment`
with and without `--features alloc`. The [integer oracle](../../crates/numkit/tests/runtime_increment.rs)
covers all ten modes. The [floating tests](../../crates/numkit/tests/decimal_increment.rs)
cover exponent extremes, mixed encodings, status, traps and agreement
between contexts.

## D4 · Product division at a target scale

**Available.** `checked_mul_div_to` on fixed and runtime scales keeps the
full product through division and rounds once at the requested scale.
Runtime scales take an explicit `i32`, or `u8` for `DotNetDecimal`. A zero
divisor returns `DivisionByZero`. An unsupported scale or a rounded
coefficient that cannot fit returns `Range`.

`mul_div_round` on IEEE words and `mul_div` on both contexts prefer the sum
of the factor exponents minus the divisor exponent. Zero times infinity
is invalid. Otherwise NaNs propagate, and division determines special
results and flags. Finite nonzero products divided by zero give signed
infinity and `DIVISION_BY_ZERO`. Zero over zero signals `DIVISION_UNDEFINED`
and `INVALID_OPERATION`.

`Context::div_to_scale` and `Context::mul_div_to_scale` use an explicit
signed scale. A finite dividend over infinity gives signed zero at that
scale. Impossible quanta and coefficients return NaN with
`INVALID_OPERATION`. As for quantize, tiny results never signal underflow.

Run `cargo test --locked --test product_division --test mixed_scale`.
With `--features alloc`, the [tests](../../crates/numkit/tests/product_division.rs)
also compare with exact fractions in all ten modes and reproduce
[R1's midpoint regression](ratios.md).

## D5 · More streaming formats

**Available for runtime scales.** `SparseSum` and `SparseDot` support
`Compact64`, `Scaled96`, `Scaled128`, `Scaled256` and `DotNetDecimal`.
Use `push` for terms or `add_product` for pairs, then `merge` before
rounding. `finish_round` prefers the finest input or product scale and
`finish_to` rounds directly at a chosen scale. `SparseSum::mean_round`
divides before rounding.

The [accumulators](../../SUPPORT.md#streaming-accumulation) default to 32
occupied base-10¹⁸ positions, with a const parameter to change capacity.
Cancellation keeps a position occupied until `clear`. Count and capacity
overflow leave the state intact. Run `cargo test --locked --test runtime_streaming`
for [permutations, merges, extreme scales and failures](../../crates/numkit/tests/runtime_streaming.rs).

Check `push`, `add_product`, `merge` and `finish_round` against integer
sums and slice results. Test empty input, permutations, partitions, distant
exponents and cancellation. Failed updates should preserve state, including
on count overflow. Measure memory against input size and occupied positions.

**Available with `alloc`.** [DecimalSum and DecimalDot](../../crates/numkit/src/reduction/big/stream.rs)
borrow terms or pairs, merge exact partial results, and finish once with a
context. Use `finish_to` to quantize directly. The [stream tests](../../crates/numkit/tests/decimal_stream.rs)
cover all ten modes, cancellation, partitions and atomic rejection. The
[allocation probe](../../tools/noalloc/src/main.rs) measures peak storage
for repeated products at sparse exponents.

## D6 · Directed ties

**Available.** [`Rounding::HalfCeiling` and `HalfFloor`](../../crates/numkit/src/midpoint.rs)
round to nearest with ties toward positive or negative infinity, like
`halfCeil` and `halfFloor` in JavaScript's `Intl`. Under the first, 2.5 rounds
to 3 and −2.5 to −2. Under the second they round to 2 and −3. An exact zero
sum stays positive and overflow gives infinity, as in the other nearest modes.

[Their tests](../../crates/numkit/tests/half_directed.rs) compare every format
with ⌊x + ½⌋ and ⌈x − ½⌉ computed on signed integers. The mode tables in the
other suites and the [rounding proofs](../../proofs/README.md) cover all ten modes.

## D7 · Remaining IEEE 754-2019 operations

**Proposed.** `compound` belongs to [A1](algorithms.md). Roots, `exp10`,
`log2p1` and half-turn trigonometry belong to the
[additional packages](enclosures.md#additional-math-packages).

| Operation | Scope and critical cases |
| --- | --- |
| Narrowing arithmetic | Round once from wide operands to a narrower word in core builds. For d128 inputs 1.0000000000000005 and 1E−40, rounding the sum to d128 and then d64 gives 1.000000000000000. One rounding gives 1.000000000000001. `Context::DECIMAL64` already does this with `alloc`. |
| `minimum`, `maximum` and the `Number` variants | Supply the magnitude forms too. The first pair propagates NaN and the variants prefer a number. Order −0 below +0. Compare with the GDA `min` and `max`, which treat signaling NaNs differently. |
| `powr` | Define the power as exp(y ln x). Unlike `pow`, negative bases, 0⁰, ∞⁰ and 1^∞ are invalid. Share the kernel from D2. |
| Scaled products | Return a significand and a separate exponent for products of a slice, sums or differences of pairs. Test inputs whose running product overflows or underflows. |
| NaN payloads | Read and set the payload on BID and DPD words for quiet and signaling NaNs. Only `Decimal::payload` is public today. Test the widest payload and values that do not fit. |

## Open questions on fixed point

- **Unsigned and wider coefficients.** All fixed types are signed and stop
  at 256 bits. `Decimal` covers larger values with `alloc`. Add either only
  for a concrete storage format or caller.
