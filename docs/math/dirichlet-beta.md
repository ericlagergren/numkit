# Dirichlet beta

With `alloc`, [`Context::dirichlet_beta(s)`](../../crates/numkit/src/math/dirichlet.rs)
evaluates the real Dirichlet L-function for the nonprincipal character
modulo four. For s > 0,

```text
β(s) = 1 − 3^(−s) + 5^(−s) − 7^(−s) + …
```

For example, β(1) = π/4, β(2) is Catalan's constant and β(3) = π³/32.
The two-argument [Euler beta function](beta.md) has a separate API.
For other real characters and integer orders see [Dirichlet L-values](dirichlet-l.md).

## Positive real arguments

For t with a Gamma(s, 1) distribution and u = exp(−2t), the expectation
of uʲ is (2j+1)^(−s). The bounded geometric partial sums converge to
1/(1+u), so β(s) = E[1/(1+u)]. This gives two useful strict bounds

```text
0 < β(s) − 1/2 = E[tanh(t)]/2 < s/2
0 < 1 − β(s) < 3^(−s).
```

The second follows from the alternating series. For d requested digits
use one-sided rounding at 1/2 if s < 10^(−d−8) and at 1 if s > 3(d+8).

For the remaining arguments, choose an even integer n. The polynomial

```text
P(u) = (3ⁿ − (1−2u)ⁿ)/(1+u)
```

has degree n−1 because the numerator vanishes at −1. The scaled
remainder 3ⁿ β(s) − E[P(u)] equals E[(1−2u)ⁿ/(1+u)]. It lies
strictly between zero and one. This controls error even when the
original alternating series converges very slowly.

The coefficient of (−u)ʲ is the sum of binomial(n,k) 2ᵏ over k > j.
Start at 3ⁿ and subtract one term at a time using exact integers.
Enclose the weighted powers by directed decimal arithmetic. At prime
bases use exact integer denominators for integral s and interval powers
via [logarithm](certified-log.md) and [exponential](certified-exp.md)
bounds otherwise. Reuse earlier powers at composite bases.

## Nonpositive integers

The continuation gives β(−k) = Eₖ/2, with signed Euler numbers defined
by the exponential generating function sech(t). This follows by taking
the Mellin transform of 1/(2 cosh t), dividing by Γ(s) and matching the
residues at s = −k. All odd indices give zero. For even indices through
256 use exact integer arithmetic and a final division by two. The
recurrence from sech(t) cosh(t) = 1 starts at E₀ = 1 and gives

```text
Eₖ = −Σ binomial(k,j) Eⱼ   for even j from 0 through k−2.
```

## Limits and verification

Positive arguments require 1 through 96 requested digits. Start at
p = d + 24 working digits and double up to 256. Use n = 2⌈11p/10⌉,
at most 564 terms. Round just inside both strict bounds. Require agreement
in representation and flags, with the rounded result outside the open
bounds to establish inexactness. The implementation has no formal proof.

Positive infinity gives one. NaNs propagate and negative infinity or
signaling NaNs raise `INVALID_OPERATION`. Unsupported finite arguments,
work limits and unresolved rounding give quiet NaN with
`INSUFFICIENT_STORAGE`.

The [generator](../../tools/dirichlet_beta.py) uses python-flint 0.9.0
and Acb's Dirichlet L-function at 300 digits for positive s and 650
digits for nonpositive integers. The [tests](../../crates/numkit/tests/dirichlet_beta.rs)
check both [reference bounds](../../crates/numkit/tests/dirichlet_beta.txt)
in ten rounding modes and selected values at 96 digits. A separate
[near-midpoint case](../../crates/numkit/tests/dirichlet_beta_hard.txt)
uses Newton iteration and an independent Acb enclosure to check that
β(s) lies less than 10⁻²⁸⁰ below 0.75. At one requested digit the
work cap leaves the midpoint unresolved.

```sh
python3 -B tools/dirichlet_beta.py
cargo test --locked -p numkit --features alloc --test dirichlet_beta
```
