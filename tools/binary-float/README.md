# Finite binary arithmetic experiment

[This standalone crate](src/lib.rs) evaluates an allocator-backed Rust
representation for [the numeric roadmap](https://github.com/ericlagergren/numkit/issues/435).
It leaves the main workspace, public API and dependencies unchanged.
The default library uses `no_std`, `num-bigint`, `num-integer` and
`num-traits`. Tests use numkit's exact rationals. Only the optional
comparison program uses Rug, MPFR and Dashu.

## Arithmetic and limits

A nonzero value is a sign, an odd integer significand and a power of two.
The significand uses `BigUint`, with native 64-bit digits on this x86-64
target. `limbs()` exposes little-endian 64-bit words on every target.
Canonicalizing trailing zeros makes equality independent of precision.
Zero has a positive sign and exponent zero. This experiment covers finite
values only, without signed zero, infinities, NaNs or a subnormal range.

A context chooses 1–8,192 significant bits and one of nearest ties-to-even,
toward zero, away from zero, toward negative infinity or toward positive
infinity. Each result reports its ordering relative to the exact answer for
the supplied operands. Use `from_ratio` for a signed integer over a positive
integer, `from_parts` for an integer times a power of two and `to_ratio`
to recover the represented value exactly. Changing precision rounds the
represented value. It cannot recover digits discarded in an earlier conversion.

Addition and subtraction align both integers exactly before cancellation.
Multiplication keeps the full product. These operations inspect the first
discarded bit and whether any lower bit is nonzero. For division and ratio
conversion, an integer comparison locates the leading bit. Shifting the
numerator or denominator yields exactly the requested number of quotient
bits. Compare twice the remainder with the divisor to resolve ties.
All operations round once, using the result sign and rounding mode.

Each input integer is limited to 131,072 bits. The leading bit of a rounded
nonzero result must lie between exponents −32,768 and +32,768 inclusive,
including any carry. These limits bound exact alignment to 73,728 bits
before addition, products to 16,384 bits and scaled ratio operands to
139,264 bits. Lower-level integer kernels may use more temporary space.
Out-of-range results and division by zero return errors. Large exponent
gaps can still be expensive. Transcendentals and enclosures remain separate
work.

## Verification and reproduction

From this directory, run

```sh
cargo test --locked
cargo check --locked --lib --target wasm32-unknown-unknown
cargo run --locked --release --features compare --bin compare -- --check
cargo run --locked --release --features compare --bin compare
```

The last two commands need a host C toolchain and the GMP and MPFR build
prerequisites. With compatible GMP and MPFR development files installed,
replace `compare` after `--features` with `system-libs` to link the installed
libraries. The test suite also runs the adapters with
`cargo test --locked --features system-libs`.

The [rational tests](tests/exact.rs) find the spacing by comparing exact
fractions with powers of two. They round to an integer on that grid using
`Rational::round` and compare both the value and rounding direction.
They cover 12 precisions, five rounding modes, ties and carries, limb
boundaries, zero denominators, cancellation and resource limits.

The [comparison program](src/bin/compare.rs) checks eight pairs of signed
ratios at 24, 53, 63, 64, 65, 128, 256 and 1,024 bits in all five modes.
Two conversions and four arithmetic operations per pair give 1,920
comparisons. All values and directions matched MPFR. The Dashu adapter
matched all values.

**Dashu addition and subtraction.** Direct finite-precision
`Context::add` and `Context::sub` in dashu-float 0.6.3 differed from the
exact-sum-then-round procedure in 61 of the 640 additions and subtractions.
The program reports this comparison separately. For example, rounding
65,537/8,191 and 17/4,294,967,291 downward to 24 bits gives
65,545 × 2⁻¹³ and 17 × 2⁻³². Their difference is just below the first
operand. The next lower 24-bit value is 8,389,759 × 2⁻²⁰. The direct
Dashu subtraction returned 16,779,519 × 2⁻²¹, which has 25 significant
bits. The timed Dashu adapter uses unlimited precision for each sum or
difference and then calls `with_precision` once. The other operations
use the requested precision directly.

## Measurements

The [full table](results.csv) reports nanoseconds per operation, rounded
to one decimal place. The host was an AMD EPYC 9V74 guest running Rust
1.101.0 with Rug 1.31.0, GMP 6.3.0, MPFR 4.2.2 and dashu-float 0.6.3.
I used the release profile, system libraries and a generic x86-64 build.
Each entry takes the median of five process medians, using
`taskset -c 4 target/release/compare`. Within a process, each median covers
nine samples of at least 10 ms with rotating backend order.

| Bits | Operation | Rust prototype | Rug / MPFR | Dashu adapter |
| ---: | --- | ---: | ---: | ---: |
| 63 | Divide | 118.8 | 45.9 | 81.3 |
| 64 | Divide | 95.7 | 43.0 | 69.1 |
| 65 | Divide | 252.3 | 61.8 | 123.4 |
| 256 | Convert ratio | 119.5 | 78.7 | 148.9 |
| 256 | Add | 134.3 | 35.6 | 235.8 |
| 256 | Multiply | 102.5 | 49.2 | 285.1 |

Timings use nearest ties-to-even, include result construction and disposal,
and exclude setup and verification. Ratio conversion starts from exact
integer operands already in each backend. Arithmetic uses the same
previously rounded values in each backend. The fixed corpus favors warm
caches. Virtual CPU scheduling, allocator behavior and backend-specific
return types affect the results. MPFR was faster throughout this sample.
The increase in division time around the first limb boundary warrants
a wider operand study before selecting a production representation.

## Finite Taylor series

The [directed series comparison](series-cost.md) uses independent exact
sums to check both endpoints at a common binary target before measuring
the lab, Rug/MPFR and numkit Decimal.
