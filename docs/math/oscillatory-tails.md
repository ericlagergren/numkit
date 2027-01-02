# Certified oscillatory integral tails

The large-argument branches for [Si and Ci](trig-integrals.md) and the
[normalized Fresnel integrals](fresnel.md) share a rotated tail enclosure.
For positive z and a, define

```text
I_a(z) = integral from z to infinity of exp(it) t^(-a) dt.
```

Rotate the integration path about z through a right angle. On the
quarter-circle of radius R, the power factor is at most R^(-a) and the
exponential has magnitude exp(−R sin(θ)). Since sin(θ) ≥ 2θ/π on this
arc, the arc integral has magnitude at most π R^(-a)/2 and tends to zero.
The path stays in the right half-plane. On the vertical ray this gives

```text
I_a(z) = i exp(iz) z^(-a) integral from 0 to infinity of
         exp(−v) (1+iv/z)^(-a) dv.
```

Write G for a gamma variable of shape a and unit scale. The power
factor is the expectation of exp(−ivG/z). The integrand before
averaging has absolute value exp(−v), so integration and expectation
can be exchanged. Integrating in v gives

```text
E_a[1/(1+iG/z)] = A − iB
A = E_a[1/(1+(G/z)^2)]
B = (a/z) E_(a+1)[1/(1+(G/z)^2)].
```

Both A and B are strictly positive. For y > 0, the finite geometric
remainder of 1/(1+y) has the sign of the first omitted power and
magnitude strictly below that power. Integrating with respect to the
gamma density yields signed one-sided remainders for A and B. After
extracting their respective first terms 1 and a/z, their magnitudes
advance by `(b+2k)(b+2k+1)/z²` at term k, with b = a or a+1. The
bound applies at any truncation, even though the infinite expansion
diverges.

Use the tail when z ≥ 16p at p working digits. Here b ≤ 2 and each
individual factor through index 2p is at most 1/4. The exact first
omitted magnitude can therefore go below 10^(-p) by index 2p. In code
the actual directed upper bound must pass the cutoff. The evaluator
checks it at every step and stops advancing if the upper magnitudes
stop decreasing. When more precision is required for a fixed z, the
threshold eventually selects the convergent Taylor series.

Let c = cos(z) and s = sin(z). The complex product i exp(iz)(A − iB)
has real part cB − sA and imaginary part cA + sB. For Si and Ci use
z = x and a = 1. Subtract the imaginary tail from π/2 for Si and
negate the real tail for Ci. For Fresnel use z = πx²/2 and a = 1/2.
The substitution from x to z gives a prefactor 1/(πx). Subtract its
product with the respective tail component from 1/2.

A phase-independent bound follows from `|1/(1+iG/z)| < 1`. For Si
this yields a radius of 1/x around π/2 before any argument reduction.
For Fresnel it gives a radius of 1/(πx) around 1/2. When x is an
integer, its squared half-turn phase is zero or one half modulo two.
The signs of A and B then determine which side of the limiting 1/2
contains each exact result, even at sparse decimal exponents where x²
cannot be represented. For other Fresnel arguments use an exact
coefficient residue to reduce x²/2 modulo two.

The [Z3 checks](../../proofs/oscillatory_tails.py) verify the finite
geometric remainder, moment recurrence, dispatch contraction, modular
reduction, correction signs at phase axes, and Taylor tail ratios.
The contour rotation and passage to the integrals use the analytic
arguments above.
