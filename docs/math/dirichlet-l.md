# Dirichlet L-values for real characters

With `special`, [`Context::dirichlet_l_integer(s, chi)`](../../crates/numkit/src/math/dirichlet/integer.rs)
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

The positive-order series uses the same precision limits as the
[Hurwitz kernel](../../crates/numkit/src/math/hurwitz.rs). Its working
limit is the smaller of `Context::MAX_PRECISION` and `u32::MAX / 2`.
Allow guard digits for refinement. Start up to 24 digits above the
request and double up to the working limit. Each
progression sums one initial term per working digit and bounds the
remaining tail with Bernoulli corrections indexed by even integers.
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

## Positive fractional orders

[`Context::dirichlet_l(s, chi)`](../../crates/numkit/src/math/dirichlet/real.rs)
takes a decimal order and the same real character table. An integral
operand, including a scaled integer, delegates to the integer method
above after an exact integrality check. Fractional orders require
10⁻¹⁰⁰⁰ ≤ s ≤ 64 and finite precision with room for the same Hurwitz
refinement as positive integer orders. Excess work, unsupported orders
and unresolved rounding signal `INSUFFICIENT_STORAGE`.
NaNs propagate before table validation. For a valid character, positive
infinity gives one and negative infinity signals `INVALID_OPERATION`.

Use the same residue progressions, bounds and rounding test as above.
Compute real powers by directed certified logarithms and exponentials
with the context precision limit. The two cancellation regimes below use
the divided difference

```text
D(x,u) = (x^(−u)−1)/u = −ln(x) (exp(w)−1)/w,    w = −u ln(x).
```

The last quotient has limit one at zero. Write it as R₀ with
Rₖ = 1 + w Rₖ₊₁/(k+2). The shift grows with working precision, so
even for |u| ≤ 0.05, |w| can exceed 1/2. In that case evaluate
(exp(w)−1)/u directly with directed rounding. Otherwise the absolute term
ratio in each remaining series is at most 1/4, so |Rₖ−1| ≤ 1/3. Starting
the backward recurrence with [0,2] is safe at every depth. Use at
most six steps beyond the working precision.

### Near one

For |δ| = |s−1| ≤ 0.05, subtract one from the original decimal before
rounding the order. This preserves the sign even when an operand would
round to one. Replace the integral in every progression by D(t,δ),
removing the common pole 1/δ. For nonprincipal characters that pole
cancels. For principal characters restore its contribution after scaling
the sum by q^(−s). First add φ(q) D(q,δ)/q, then φ(q)/(qδ). Keeping
the finite part until the last addition allows it to decide a rounding
direction at a representable pole term.

### Near zero

For 0 < s ≤ 10⁻⁵, choose the smallest divisor d of q for which the
values on units modulo q induce a valid character modulo d. For this
character sum the progressions of (ζ(s,a)−ζ(0,a))/s. Replace each
finite power by D(x,s), the tail integral by t(1+D(t,s))/(s−1)
and the endpoint term by D(t,s)/2. Cancel the initial s in every
Bernoulli correction and the first omitted term. The strict remainder
bound is preserved because s is positive.

Let C be the exact rational L(0) of the reduced character. Multiply
the signed sum of divided differences by d^(−s) and add C D(d,s)
to get Y. This gives L(s) = C + s Y. Restore each missing Euler factor
for primes p dividing q but not d exactly once. With χ now the reduced
character, write

```text
F(s) = 1 − χ(p) p^(−s) = F₀ + s G
F₀   = 1 − χ(p)        G = −χ(p) D(p,s)
(C,Y) ← (C F₀, Y F(s) + C G).
```

This retains the side of a nonzero constant and higher-order zeros of
imprimitive characters. For example the principal character modulo 30
gives a result of order 10⁻³⁰⁰⁰ at s = 10⁻¹⁰⁰⁰.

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
cargo test --locked -p numkit --features special --test dirichlet_l_integer --test dirichlet_beta --test hurwitz_zeta
```

The [fractional generator](../../tools/dirichlet_l.py) produces 25
[Acb enclosures](../../crates/numkit/tests/dirichlet_l.txt), including
both sides and equality at the 10⁻⁵ cutoff. The [tests](../../crates/numkit/tests/dirichlet_l.rs)
also check all three progression forms at 35 digits, cover displacements
of 10⁻⁵⁰⁰⁰ from the pole and compare the near-zero β value across all
ten rounding modes.

```sh
python3 tools/dirichlet_l.py | diff -u crates/numkit/tests/dirichlet_l.txt -
cargo test --locked -p numkit --features special --test dirichlet_l
```
