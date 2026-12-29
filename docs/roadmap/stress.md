# Adjudicating decNumber differences

Run `tools/stress.sh` from the repository root with Python 3.12, libmpfr6,
GCC and Rust. It checks the complete generated input and ICU decNumber 3.68
output against a pinned digest, then compares all 24,000 cases. Each difference
must pass [a separate calculation](../../tools/stress.py) **and** match its
[row in the register](../../crates/numkit/tests/support/stress.tsv).
The original runner remains available as
`PROFILE=stress STRICT=1 tools/fuzz.sh 7219 24000` and deliberately fails
on any difference. To replay just the adjudicated results offline, run
`cargo test --locked --features alloc --test dectest reviewed_stress_cases`.

The former guide reported 741 differences. At revision `bbed84d9` the
checked-in group counts already totaled 751. Replaying the original runner
reproduced every group hash. The new table expands those same groups into
331 reference differences and 420 semantic differences.

The register contains the full inputs, context and three outcomes for every
case. `reference` means decNumber does not supply the expected result for
this contract. `semantic` marks different representation policies or a
weaker accuracy allowance. Neither label establishes an upstream bug.
The final column identifies the calculation below. The rules check numkit's
answer independently of which library agrees with it. The arithmetic
references still depend on libmpdec for decimal rounding and flags.

## Decisions for seed 7219

The rules refer to [General Decimal Arithmetic 1.70](https://speleotrove.com/decimal/decarith.pdf).
The section names below identify the applicable operations. These decisions
are scoped to the inputs in the register.

| Rule | Cases | Derivation |
| --- | ---: | --- |
| `next-zero` | 7 | Next-toward, pp. 34–35, and Clamped, p. 51. At precision one, stepping from ±10^Emin toward zero rounds a tiny inexact value to signed zero at Etiny. This signals Subnormal, Underflow, Inexact, Rounded and Clamped. |
| `half-power` | 6 | Power, pp. 35–36. Verify an exact square root by squaring it, then pad to precision. A nonintegral exponent still signals Inexact and Rounded. |
| `integer-power` | 146 | Form the exact product with Inexact trapped. For negative powers divide one by the product once. Check the destination exponent and conditions too. A finite inexact power has a one-ulp allowance under GDA. The test requires the specific rounded value. Exact cohorts and overflow follow the ordinary exponent and directed overflow rules. |
| `single-round` | 8 | Add, subtract and fused-multiply-add. Retain the entire exponent gap, then round once. This includes 05up next to a power of ten. |
| `zero-quantum` | 129 | Remainder and remainder-near. A signed zero dividend gives the same signed zero with the smaller operand exponent, clamped into the destination range. |
| `integer` | 121 | Round-to-integral-exact and round-to-integral-value, p. 39. numkit rounds to exponent zero independently of interchange encoding limits. Only the exact variant reports discarded digits. Test the numerical operation before encoding. |
| `payload` | 84 | NaN propagation, pp. 10–11 and 22–23. Prefer the first signaling operand, quiet it and raise Invalid operation. Keep the sign and the low p − clamp payload digits, including the zero-capacity case. |
| `directed-exp`, `directed-ln` | 142 | Exp and ln, pp. 29–31. Bound the decimal input in binary and evaluate both monotone endpoints outwards with MPFR. Both bounds must round half-even to identical digits and flags. GDA permits up to one ulp error for inexact results. |
| `log-ten` | 10 | Log10, p. 31. For a power of ten, round its adjusted exponent half-even. |
| `exp-tiny` | 96 | Since exp(3) > 10, x < 3(Etiny − 1) implies exp(x) < 10^(Etiny − 1). Round half-even to positive zero at Etiny with all five tiny-zero conditions. |
| `directed-squareroot` | 2 | Square-root. Directed MPFR bounds agree after rounding to the full requested precision. An inexact normal result retains trailing zeros. |

The eight three-way cases are the seven `next-zero` rows and **f17520**.
In the latter case 40E49 = (2 × 10²⁵)². The exact root lies between the
two neighboring values returned by the references. Rounding the root
under 05up cannot change an already representable number. A smaller
example is 9 raised to 0.5 at precision one rounded down. Both external
implementations give 2 and the exact root is 3.

## Reviewing changes

The audit uploads the raw report, versions and reconstructed table. Check
a changed case against its specification and reproduce it at the smallest
precision and magnitude that preserve the disagreement. A new result outside
the rules or opposed by the independent calculation fails the job. Leave it
unresolved until the cause is known. For a numkit defect retain a failing
regression and correct the implementation before updating the register.
For a reference or semantic difference document the reasoning and add the
exact row. Also review disappearing differences. Never refresh the baseline
solely to make CI pass.
