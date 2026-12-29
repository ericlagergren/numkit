# Binary arithmetic and MPFR flags

The [integration test](../../crates/numkit/tests/binary_mpfr.rs) compares
the public `binary::Context` operations with MPFR 4.2.2 through gmpy2
2.3.2. It checks 39 cases at each of five precisions in five rounding
directions, giving 975 comparisons. The operations are rounding, addition,
subtraction, multiplication, division, truncated remainder, fused
multiply-add, square root and hypot. The test compares signed zeros and
infinities exactly and checks that invalid results are quiet NaNs.

## Matching precision and range

The [generator](../../tools/binary_mpfr.py) constructs exact dyadic inputs
before applying the destination context. It uses the IEEE binary32,
binary64 and binary128 formats, a three-bit format with normal exponents
−4 through 4, and a 257-bit format with normal exponents −1024 through
1024. For p bits and normal adjusted exponents a through b, the smallest
positive value is 2^(a−p+1). MPFR uses significands in [1/2, 1), so
the generator sets `emin = a−p+2`, `emax = b+1` and enables gradual
underflow with `subnormalize=True`.

Each [fixture row](../../crates/numkit/tests/binary_mpfr.txt) starts
with p, a, b, the MPFR operation and a bit indicating a tiny exact
result. The operands precede five results in order of numkit rounding
mode, `HalfEven`, `Floor`, `Ceiling`, `Down` and `Up`. These select
nearest-even, toward −∞, toward +∞, toward zero and away from zero.
The suffix on each result records MPFR's flags for that operation.

| Suffix | MPFR condition | numkit check |
| --- | --- | --- |
| `i` | Inexact | `INEXACT` and `ROUNDED` |
| `o` | Overflow | `OVERFLOW` |
| `u` | Underflow | Check tininess separately as below |
| `v` | Invalid operation | `INVALID_OPERATION`, plus `DIVISION_UNDEFINED` for 0/0 |
| `z` | Division by zero | `DIVISION_BY_ZERO` |
| `-` | None | No MPFR flags |

## Tininess and traps

The generator uses exact rational arithmetic to test whether the
unrounded magnitude lies strictly between zero and 2^a. For square root
and hypot it compares squared magnitudes. Numkit signals `SUBNORMAL` in
this interval and adds `UNDERFLOW` only if the result is inexact.

For example, at three bits with minimum normal 1/16, dividing 1/16 by
two gives an exact subnormal. MPFR subnormalization raises underflow,
while numkit sets only `SUBNORMAL`. In contrast, multiplying 1/16 by
15/16 gives 15/256. Nearest-even rounding already reaches 1/16 at full
precision. MPFR raises only inexact, while numkit records `SUBNORMAL`,
`UNDERFLOW`, `INEXACT` and `ROUNDED`. Across all modes and precisions
the test checks 50 exact subnormal results and 30 tiny results rounded
to the smallest normal magnitude without an MPFR underflow flag.

MPFR has no separate flags for `SUBNORMAL`, `ROUNDED` or
`DIVISION_UNDEFINED`. The test verifies these numkit conventions and
checks deferred traps, accumulated flags after a second operation and
reset with `clear_status`.

## Binary polar coordinates

The [polar generator](../../tools/binary_mpc.py) uses MPFR 4.2.2 and
MPC 1.4.1 through gmpy2 2.3.2. The 52 complex inputs include all four
signed origins, signed axes, all quadrants, infinities and component
ratios of 2⁸⁰ and 2⁻⁸⁰. Every finite input is an exact dyadic number.

Each [polar row](../../crates/numkit/tests/binary_mpc.txt) gives the
precision, real and imaginary parts, and the two components of an exact
principal square root when tested. Two dashes mark an omitted root.
Five pairs follow in the same rounding order as above. MPFR computes
each angle with `atan2(y, x)` and magnitude with `hypot(x, y)`. At
24, 53 and 113 bits with wide exponent limits, the test checks 1,560
scalar results, flags, deferred inexact traps and reset.

MPC phase and magnitude must agree with MPFR in nearest-even mode,
including the signs of zeros. The default 53-bit `Complex<Float>` methods
`try_arg` and `try_abs` supply 104 comparisons against these results.
Sixteen `try_sqrt` cases check exact MPC components, including both
sides of the negative real axis distinguished by signed imaginary zero.
The comparisons cover these inputs. They establish no general rounding
guarantee for composite complex operations.

The directed scalar checks use MPFR directly. In gmpy2 2.3.2 with
24 bits and `RoundDown`, `abs(gmpy2.mpc(1, 1))` returned the upper
neighbor of √2 (1.41421366), while `gmpy2.hypot(1, 1)` returned
the lower neighbor (1.41421354). This discrepancy was observed through
the Python interface. Its source remains unresolved.

```sh
python3 -B tools/binary_mpfr.py | diff -u crates/numkit/tests/binary_mpfr.txt -
python3 -B tools/binary_mpc.py | diff -u crates/numkit/tests/binary_mpc.txt -
cargo test --locked -p numkit --features alloc --test binary_mpfr
```
