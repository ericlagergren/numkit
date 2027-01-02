# Real polygamma for positive arguments

With `special`, [`Context::polygamma(n, x)`](../../crates/numkit/src/math/gamma/polygamma.rs)
computes the derivative of order n of the digamma function.
`Context::trigamma(x)` is the order-one case. For example, ψ′(1) = π²/6.
Order zero delegates to [digamma](digamma.md) with its own domain and limits.

For positive orders the result is positive for odd n and negative for even n.

| Input | Result |
| --- | --- |
| x > 0, finite | Orders 1 to 32 and positive finite precision |
| Either signed zero | Right-hand limit, signed infinity with division by zero |
| Positive infinity | Signed zero |
| Negative x, including negative infinity | Quiet NaN with invalid operation |

NaNs follow the context's propagation rules. The working precision limit
is the smaller of `Context::MAX_PRECISION` and `u32::MAX / 3`.
The destination limit is 64 digits below that. For positive finite inputs,
excessive order, unlimited precision, out-of-range precision and unresolved
evaluations give a quiet NaN with `INSUFFICIENT_STORAGE`.

## Summation and tail

The magnitude is n! times the sum of (x+j)⁻⁽ⁿ⁺¹⁾ from j = 0 to infinity.
For p working digits, if x is below 3p, first sum 3p positive terms.
Let t be the argument at the start of the remaining sum and set u = 1/t.
The Euler–Maclaurin expansion of the tail, including the n! factor, is

```text
(n−1)! u^n + n! u^(n+1)/2
    + sum_(r≥1) B_(2r) ((n+2r−1)!/(2r)!) u^(n+2r).
```

The [Bernoulli coefficients](discrete.md) come from exact rational
numbers. The error has the first omitted term's sign and at most its
magnitude. To see this, write the tail as the integral from zero to
infinity of vⁿ exp(−t v)/(1−exp(−v)) and use the partial fraction identity

```text
1/(1−exp(−v)) = 1/v + 1/2 + sum_(k≥1) 2v/(v²+(2πk)²).
```

For each k the finite geometric expansion in v²/(2πk)² leaves a
remainder equal to the first omitted term divided by 1+v²/(2πk)².
Its sign is the same for all k. Integration preserves these bounds.

All positive powers use directed products. The algorithm rounds the two
final endpoints, requiring the same representation and inexact flags.
The working precision starts 24 digits above the request and doubles as needed.
The number of terms grows with precision. There is no formal proof of the implementation's
rounding guarantees.

## Extreme inputs

At small x the leading term n!/xⁿ⁺¹ has a positive relative correction
below 2xⁿ⁺¹ by comparison with the sum of 1/j² for j ≥ 1. At large x,
integral comparison places the magnitude strictly between (n−1)!/xⁿ
and that value times (1+n/x). For corrections much smaller than the
destination grid, the implementation separates the decimal exponent
and uses directed powers of the mantissa at 12 guard digits. The known
correction direction distinguishes a result just past a rounding
boundary from one exactly on it.

The [tests](../../crates/numkit/tests/polygamma.rs) compare
[mpmath values](../../tools/polygamma.py) generated independently at
215 and 275 digits. They also check the derivative recurrence at 128
digits, every rounding mode at order 32, and input exponent limits.
