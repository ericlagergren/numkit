# IEEE binary128 conversion

The [implementation](../crates/numkit/src/binary128.rs) works with raw
`u128` bits under the `alloc` feature. The sign occupies bit 127,
the biased exponent occupies bits 112 through 126 and the low 112 bits
store the fraction. Load and store the word in the byte order used by
the data source. No native floating-point type is required.

| Input | Decimal | Rational |
| --- | --- | --- |
| Finite and nonzero | Exact | Exact |
| Zero | Preserves the sign | Both signs become zero |
| Infinity | Exact, including the sign | NonFinite |
| NaN | Inexact signed quiet NaN without payload | NonFinite |

Output methods round once. The returned ordering compares the signed
result to the exact input. A decimal NaN gives a signed quiet NaN and
no ordering. Decimal zeros and infinities preserve their signs. A small
nonzero negative input can produce negative zero. At a tie, even and
odd refer to the binary significand. ZeroFiveUp rounds inexact results
to an odd significand.

## Integer arithmetic and range

The smallest positive binary128 number is 2⁻¹⁶⁴⁹⁴. Every value and
rounding midpoint is an integer multiple of 2⁻¹⁶⁴⁹⁵, hence of 10⁻¹⁶⁴⁹⁵.
For a longer decimal input, discard digits beyond that fractional place
and remember whether any was nonzero. The tail cannot cross a grid
boundary. It can turn an exact result into an inexact one or move a
midpoint to the upper side in magnitude.

The leading binary exponent of a fraction differs by at most one from
the difference in bit lengths. One integer comparison locates it.
Scale the numerator or denominator to the final spacing, clamping the
spacing at the subnormal step. Integer division then gives the truncated
significand. Twice the remainder compared with the denominator locates
the input relative to the midpoint. A rounding carry can reach the
least normal or infinity.

## Checks

The [Rust tests](../crates/numkit/tests/binary128.rs) check exact finite
round trips, signed zeros, special values, extremely long tails and ties
for all ten modes, including the transition from the largest finite value
to infinity. They compare decimal and rational results with
[136 reference encodings](../crates/numkit/tests/binary128.txt).

The [generator](../tools/binary128.c) uses glibc `strtof128` for the
four standard directions and checks nearest-even agreement with GCC
`strtoflt128`. On x86-64 Linux with glibc 2.41 and GCC 14.2, the latter
gave zero for upward rounding of 3 × 10⁻⁴⁹⁶⁶ and infinity for downward
rounding of 10⁵⁰⁰⁰. Exact positive inputs require the least subnormal
and the largest finite number in those cases. The reference file uses
glibc's directed results. Regenerate from the repository root with

```sh
mkdir -p target
gcc -std=c11 -Wall -Wextra -Werror -frounding-math tools/binary128.c -lquadmath -lm -o target/binary128-oracle
target/binary128-oracle | diff - crates/numkit/tests/binary128.txt
cargo test --locked -p numkit --features alloc --test binary128
```
