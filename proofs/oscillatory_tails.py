"""Algebra used in the Si/Ci and Fresnel enclosures."""

import z3 as z

from odd_rational import prove


# One geometric step factors the exact residual of 1/(1+y).
y, power, residual = z.Reals("y power residual")
for sign in (1, -1):
    prove(f"oscillatory geometric remainder sign {sign}",
          [y > 0, power > 0, residual*(1+y) == sign*power],
          z.And(0 < sign*residual, sign*residual < power))
    prove(f"oscillatory geometric remainder step {sign}",
          [y >= 0, residual*(1+y) == sign*power],
          (residual-sign*power)*(1+y) == -sign*power*y)

# After normalization, the odd component uses the same even moment at
# shape a+1. The second-moment recurrence uses x = 2a+2n and x+2.
x, factor, inv, phase, term, next_term = z.Reals(
    "x factor inv phase term next_term")
prove("oscillatory two-factor moment recurrence",
      [x > 0, 4*factor == x*(x+2), inv > 0, inv*phase == 1,
       next_term == term*inv*inv*factor],
      4*phase*phase*next_term == term*x*(x+2))

# At the large-argument dispatch, even after raising the gamma shape by
# one, each factor through index 2p is bounded by 1/4. Two such factors
# reduce the result by more than a decimal digit.
p, n, a = z.Reals("p n a")
prove("oscillatory tail dispatch contracts through twice the precision",
      [p >= 1, phase >= 16*p, 0 <= n, n <= 2*p-1, 0 < a, a <= 2],
      4*(a+n) <= phase)
prove("oscillatory pair contraction beats one decimal digit",
      [0 < term, 0 <= next_term, 16*next_term <= term],
      10*next_term < term)

# i(c+is)(A-iB) has real part cB-sA and imaginary part cA+sB.
# Fresnel subtracts these components from one half.
even, odd, cosine, sine, re, im = z.Reals("even odd cosine sine re im")
prove("Fresnel even axis approaches both limits from below",
      [even > 0, odd > 0, cosine == 1, sine == 0,
       re == cosine*odd-sine*even, im == cosine*even+sine*odd],
      z.And(re > 0, im > 0))
prove("Fresnel odd axis gives opposite correction signs",
      [even > 0, odd > 0, cosine == 0, sine == 1,
       re == cosine*odd-sine*even, im == cosine*even+sine*odd],
      z.And(re < 0, im > 0))

# The scalar Fresnel reducer squares a coefficient residue modulo four
# times the denominator of x^2. The omitted quotient adds whole turns.
coefficient, residue, modulus, q = z.Reals("coefficient residue modulus q")
prove("Fresnel coefficient square preserves the half-turn residue",
      [coefficient == residue+q*modulus],
      coefficient**2-residue**2 == modulus*q*(coefficient+residue))

# Once the Taylor side reaches these bounds, immediate and subsequent
# terms contract. The integration factor of either series contracts too.
square = z.Real("square")
prove("Si and Ci Taylor term ratio decreases below one",
      [n >= 1, 0 <= square, square <= (n+1)*(n+2)],
      square*n < (n+1)*(n+2)**2)
prove("Fresnel integrated Taylor term ratio decreases below one",
      [n >= 0, 0 <= square, square <= (n+1)*(n+2)],
      square*(2*n+1) < (n+1)*(n+2)*(2*n+5))
