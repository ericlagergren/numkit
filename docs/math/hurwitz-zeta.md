# Real Hurwitz zeta

With `alloc`, [`Context::hurwitz_zeta(s,a)`](../../crates/numkit/src/math/hurwitz.rs)
takes the order s and shift a as decimal operands and returns a
`Decimal`. For s > 1 it computes the sum of (a+k)⁻ˢ over integers k ≥ 0.
For 0 < s < 1 it uses the real analytic continuation. For example,
ζ(2, 1/2) = π²/2, and ζ(s, 1) is the Riemann zeta function.

| Input | Result |
| --- | --- |
| Finite s ≥ 0 and finite a > 0 | Supported real domain, subject to the limits below |
| s = 0 | 1/2 − a by context subtraction |
| s = 1 | +∞ with `DIVISION_BY_ZERO` |
| Negative s, nonpositive a or either input infinite | Quiet NaN with `INVALID_OPERATION` |
| NaN | Propagate and quiet, with `INVALID_OPERATION` for signaling inputs |

The series requires finite precision. If the required intermediates or
indices cannot be represented, or refinement cannot decide the rounding,
the result is quiet NaN with `INSUFFICIENT_STORAGE`.

## Finite sum and tail

At p working digits take N = p if a < p and N = 0 otherwise. Sum
(a+k)⁻ˢ for 0 ≤ k < N. Use [interval arithmetic](../../crates/numkit/src/interval.rs)
with directed rounding throughout. Evaluate integral powers by repeated
squaring of the reciprocal. For fractional powers use directed
[logarithms](certified-log.md) and [exponentials](certified-exp.md).

For t = a+N, the remaining Euler–Maclaurin expansion is

```text
t^(1−s)/(s−1) + t^(−s)/2
    + sum_(r≥1) B_(2r) (s)_(2r−1) t^(−s−2r+1) / (2r)!
```

Here B denotes the [Bernoulli numbers](discrete.md) and (s)ⱼ is the
rising factorial. Subtract one from the original s when enclosing
the pole denominator so the working precision does not erase a small
difference from one.

The expansion need not converge. Its error has the first omitted
term's sign and is strictly smaller in magnitude. To see this, remove
the first two terms from the Mellin integral for ζ(s,t). What remains is
the integral from zero to infinity of v^(s−1) exp(−tv)/Γ(s) times

```text
1/(1−exp(−v)) − 1/v − 1/2 = sum_(k≥1) 2v / (v² + (2πk)²).
```

The subtracted integral also converges for 0 < s < 1, extending the
identity there. For each k expand the denominator as a finite geometric
series in −v²/(2πk)². The remainder equals the first omitted term
divided by 1+v²/(2πk)². All these remainders have the same sign. The
positive integration weight preserves the strict bound.

At s ≥ 2 and an absolute adjusted exponent of a greater than p+8,
integral comparison suffices. Both a⁻ˢ and a^(1−s)/(s−1) are strict
lower bounds, and their sum is a strict upper bound.

When s > 1 and s > t, the Bernoulli terms may grow from the start.
Apply the same integral comparison to the remaining sum starting at t.
Add its integral and enclose the positive correction by [0, t⁻ˢ].
The finite prefix grows with precision until this suffices or the
Euler–Maclaurin expansion becomes useful.

For a = 1 and 0 < s < 1/2 the first omitted correction at t = 1 is
strictly between zero and s/12. Hence −1/2 − 2s < ζ(s,1) < −1/2.
For s ≥ 2 the positive tail after 1 is less than 3 · 2⁻ˢ by integral
comparison. When these bounds place the result within a small fraction
of the last requested digit, round on the proved side of −1/2 or 1.

## Rounding and verification

Use the one-sided rounding limits inside the open bounds. Require
agreement on the representation and flags, an interval excluding zero,
and a rounded result outside the open interval to establish inexactness.
Only the selected flags are applied to the caller. This implementation
has no machine-verified rounding proof.

Start 24 digits above the request and double as needed.
The initial sum and Bernoulli correction budget grow with precision.

The [generator](../../tools/hurwitz_zeta.py) uses python-flint 0.9.0
at 360 decimal digits to produce [Arb bounds](../../crates/numkit/tests/hurwitz_zeta.txt).
The [tests](../../crates/numkit/tests/hurwitz_zeta.rs) check integral
orders in all ten rounding modes, fractional orders including either
side of a zero, distances of 10⁻⁸⁰ to the pole, the shift recurrence,
a 96-digit π² identity and shifts at the exponent limits.

```sh
python3 -B tools/hurwitz_zeta.py
cargo test --locked -p numkit --features alloc --test hurwitz_zeta
```
