# Decimal constants



With `alloc`, call these methods on a `Context`. The returned `Decimal`
uses the caller's precision, rounding mode and exponent range. Compute
the desired constant directly. Doubling an already rounded π, for example,
can lose a digit.

| Method | Value | Construction |
| --- | --- | --- |
| `ln_2`, `ln_10` | ln 2, ln 10 | [Certified logarithms](certified-log.md) |
| `sqrt_2` | √2 | `sqrt_round` with the caller's mode |
| `golden_ratio` | φ | Integer square root |
| `pi`, `tau`, `frac_pi_2`, `frac_pi_4` | π, 2π, π/2, π/4 | Chudnovsky's series |
| `gamma(0.5)` | √π | Integer square roots of bounds on π at twice the working precision |
| `euler_gamma` | γ | Exponential series weighted by harmonic numbers |
| `catalan` | G | Integral of a geometric series |
| `apery` | ζ(3) | Alternating binomial series |

Euler’s number has a different rounding rule. `Context::e()` calls
`exp(1)` and rounds to nearest with ties to even. For example, at
three digits with `Rounding::Floor`, `e()` returns 2.72. To obtain
2.71, call `exp_certified(&Decimal::ONE)` on the same context.

The [second-kind Bessel functions](bessel-second.md) use bounds on
γ and π/2 before rounding their final values.

## Rounding and refinement

The [integer enclosures](../../crates/numkit/src/math/constants.rs)
start at the result precision plus 16 places and double the working
precision on an undecided step. Both endpoints must round to the same
representation with the same flags, and the rounded result must lie
strictly outside the interval. This last test establishes inexactness
even for γ and G, whose irrationality is unknown. Only the agreed flags
reach the caller. A request for unlimited precision, or an allocator that
refuses the space, returns a quiet NaN with `INSUFFICIENT_STORAGE`.

An irrational constant lies at no rounding boundary, so the refinement
ends for every constant here except possibly γ and G. If one of those
were rational and equal to a boundary of the context, the refinement
would continue until memory runs out. No such case is known. The integer-root
operation `sqrt_2` follows `sqrt_round` instead, including `INVALID_OPERATION`
at unlimited precision.

For p working places the integer scale is B = 10ᵖ. The lower and upper
bounds use floor and ceiling in each division, respectively. With
r = floor(√(5B²)), floor((B+r)/2) gives the lower bound for Bφ, and
adding one gives an upper bound.

## Series bounds

**Euler–Mascheroni.** Write Ein(x) = ∫₀ˣ (1−exp(−t))/t dt. The identity
Ein(x) = γ + ln x + E₁(x) uses E₁(x) = ∫ₓ^∞ exp(−t)/t dt. For x = 3p,
0 < E₁(x) ≤ exp(−x)/x < 1/B. Differentiating exp(x) Ein(x) gives
exp(x) Ein(x) + (exp(x)−1)/x. Matching coefficients gives the series
with terms bₖ = Hₖ aₖ where aₖ = xᵏ/k! and H₀ = 0. Update aₖ = x aₖ₋₁/k
and bₖ = (x bₖ₋₁ + aₖ)/k. Divide the sum of b by the sum of a, subtract
the enclosed logarithm of x and allow one lower unit for E₁. After
k = 3x the next a ratio is below 1/3 and the next b ratio is at most
(1 + 1/(k+1))/3 < 1/2. Each tail is therefore bounded by its last
included term.

**Catalan.** Integrate −ln t/(1+t²) over [0,1]. Expand 1/(1+t²) in
powers of (1−t²)/2 with initial coefficient 1/2. Term k without the
logarithmic weight integrates to aₖ, with a₀ = 1/2 and
aₖ = k aₖ₋₁/(2k+1). With the weight, b₀ = 1/2 and
bₖ = (k bₖ₋₁ + aₖ)/(2k+1). These follow by integration by parts,
or by differentiating the beta integral for tˢ at s = 0. The tail
after m terms is at most 2⁻ᵐ since ∫₀¹ −ln t dt = 1. The bit length
of B suffices for m.

**Pi.** Sum Chudnovsky's series with binary splitting and divide once.
The [bounds](../../crates/numkit/src/math/work.rs) are integers three
units of 2⁻ᵇ on either side of the quotient, for b fractional bits.
Convert to the decimal grid outwards and scale the enclosure before
rounding.

**Apéry.** Use
ζ(3) = (5/2) Σ (−1)ᵏ⁻¹ / (k³ binomial(2k,k)) from k = 1.
The ratio of successive magnitudes is k³/(2(k+1)²(2k+1)) < 1/4.
Stop when the lower bound of a magnitude reaches zero. Its upper bound
then covers the remainder with the first omitted sign. At most 2p+1
terms suffice since 4²ᵖ > (5/4)10ᵖ. Form the ratio factors as big
integers from k = 1,000,000, where they leave `u64`.

The series for γ, G and ζ(3) use a linear number of steps in p with
growing integers, so their runtime grows quadratically.

[Certified arctangent](certified-atan.md) uses the same bounds on π
for quarter and half multiples of π during argument reduction.

## Verification

Regenerate [reference endpoints](../../crates/numkit/tests/math_constants.txt)
with `python3 tools/decimal_constants.py` and python-flint 0.9.0.
Arb must place the value strictly between adjacent decimals at 300
fractional places. The [tests](../../crates/numkit/tests/math_constants.rs)
check both bounds in all ten rounding modes through 256 significant
digits, plus tight exponent limits, sticky flags, traps and exact
contexts. [Longer results](../../crates/numkit/tests/wide_precision.rs)
are checked past 100,000 digits.

```sh
cargo test --locked --features alloc --test math_constants --test certified_log
```
