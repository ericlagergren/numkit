# Integer Dirichlet L-values for real characters

With `alloc`, [`Context::dirichlet_l_integer(s, chi)`](../../crates/numkit/src/math/dirichlet/integer.rs)
takes an `i32` order and an `&[i8]` character table. List the residues
χ(0), …, χ(q−1) for modulus q. Both primitive and imprimitive real
characters are supported. The modulus is the length of the table,
including all nonunits. For s > 1 the function sums χ(k)/kˢ for
k ≥ 1. Other supported orders use analytic continuation.

| Table | Corresponding function |
| --- | --- |
| `[1]` | [Riemann ζ(s)](riemann-zeta.md) |
| `[0, 1]` | (1−2⁻ˢ) ζ(s) |
| `[0, 1, 0, -1]` | [Dirichlet β(s)](dirichlet-beta.md) |
| `[0, 1, 0, 0, 0, 1, 0, -1, 0, 0, 0, -1]` | (1+3⁻ˢ) β(s) |

Check q ≤ 32 before reading the table. Reject an empty table. Each
unit modulo q must map to +1 or −1 and every nonunit to zero. Check
χ(ab mod q) = χ(a)χ(b) on all q² pairs. This forces χ(1 mod q) = 1,
including for q = 1. Invalid tables in the size budget give quiet NaN
with `INVALID_OPERATION`. Excess length or an order outside −32 through
64 gives quiet NaN with `INSUFFICIENT_STORAGE`.

The [quartic method](dirichlet-l-quartic.md) also accepts characters
taking values ±i and rounds a complex result at integer orders.

## Residue progressions and the pole

Group the defining series by positive representatives a = 1, …, q.
This gives the meromorphic identity

```text
L(s, χ) = q^(−s) Σ χ(a) ζ(s, a/q).
```

For positive integer orders enclose each progression with the
[Hurwitz Euler–Maclaurin expansion](hurwitz-zeta.md#finite-sum-and-tail).
Form a/q with directed division and retain an interval throughout.
At s = 1 the principal character gives positive infinity and
`DIVISION_BY_ZERO`. Otherwise some unit u has χ(u) = −1. Multiplication
by u permutes the units, so Σ χ(a) = −Σ χ(a) = 0.

The common residue of the Hurwitz terms at one therefore cancels.
For t = N + a/q the leading integral is

```text
t^(1−s)/(s−1) = 1/(s−1) − ln(t) + O(s−1).
```

Keep only −ln(t) at one, using [directed logarithms](certified-log.md).
The other terms and the strict first-omitted-term bound remain valid
there because the subtracted Mellin integral converges at one.
The q^(−s) multiplier is applied after cancellation, so its derivative
multiplies zero. Divide the signed sum by the exact integer qˢ.

The positive-order series requires 1 through 96 requested digits.
Start 24 digits above the request, doubling up to 256 working digits.
Per progression and attempt use at most 256 initial terms, 112 Bernoulli
terms including the omitted term and 1,024 places for a certified log.
At least one unit has a nonzero coefficient and each remainder bound
is strict. The signed sum therefore lies strictly inside its enclosure.
Use the [Hurwitz rounding test](hurwitz-zeta.md#rounding-and-verification)
for matching values and flags. Excess precision, an exact context, an
arithmetic limit or unresolved rounding gives quiet NaN with
`INSUFFICIENT_STORAGE`.

## Nonpositive orders

For n = 1−s, substitute ζ(1−n,x) = −Bₙ(x)/n. Here Bₙ is the Bernoulli
polynomial from t exp(xt)/(exp(t)−1). The implementation evaluates

```text
q^n B_n(a/q) = Σ_(k=0..n) binomial(n,k) q^k B_k a^(n−k)
L(1−n, χ) = −Σ χ(a) q^n B_n(a/q) / (nq).
```

Use [B₁ = −1/2](discrete.md) and Horner evaluation with exact rational
coefficients, at most 34 per polynomial. The sole residue modulo one
uses a = 1, giving ζ(0) = −1/2. At larger moduli the principal character
gives zero at order zero. Convert the final fraction once with
`Rational::to_decimal`. In an exact context a repeating result gives
quiet NaN with `INVALID_OPERATION`.

## Independent checks

The [generator](../../tools/dirichlet_l_integer.py) uses python-flint
0.9 to compute 46 [Acb references](../../crates/numkit/tests/dirichlet_l_integer.txt).
For nonpositive orders it also divides the rational series for
t Σ χ(a) exp(−at) by 1−exp(−qt), whose coefficient of t^(k+1)
is (−1)^k L(−k,χ)/k!. The [tests](../../crates/numkit/tests/dirichlet_l_integer.rs)
check all ten rounding modes, status flags, induced characters and
invalid tables. Run from the repository root.

```sh
python3 tools/dirichlet_l_integer.py | diff -u crates/numkit/tests/dirichlet_l_integer.txt -
cargo test --locked -p numkit --features alloc --test dirichlet_l_integer --test dirichlet_beta --test hurwitz_zeta
```
