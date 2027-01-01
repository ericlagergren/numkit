"""Numerical invariants for lifting the polylogarithm and elliptic limits."""

import z3 as z

from odd_rational import prove

# For u > 0, the integral for -Li_s(-u) has an additional factor
# 1/(1+u exp(-t)) compared to the integral for u. The error integrand
# is bounded by replacing the difference of the factors with u exp(-t).
v, f = z.Reals("v f")
prove("polylog negative integral correction",
      [v > 0, f*(1+v) == 1], z.And(0 < 1-f, 1-f < v))

# In the positive series, add the k=2 term to the integral from 2
# to infinity. Divide by x^2 / 2^s to leave 1 + 2/(s-1).
s, r = z.Reals("s r")
prove("polylog positive integral majorant", [s >= 2, r*(s-1) == 2],
      z.And(r > 0, 1+r <= 3))

# Four additional order bits buy at least a factor of ten. The
# inequality holds at exponent zero and is preserved by this step.
a, b = z.Reals("a b")
prove("polylog four bits per decimal digit", [a >= b, b > 0], 16*a >= 10*b)
x, scale, grid = z.Reals("x scale grid")
prove("polylog order shortcut below rounding grid",
      [x > 0, scale > 0, grid > 0, x*10**10 <= scale*grid],
      3*x*x < scale*x*grid/10**5)

# In descending Horner evaluation, after adding the jth constant
# it must acquire a factor t^(s-j)/(s-j)! by the final stage.
# Extending an existing coefficient by one divisor preserves this
# partial-product invariant, independently of the new constant.
n, d, t, power, coefficient, nxt = z.Reals("n d t power coefficient nxt")
prove("polylog inversion factorial recurrence",
      [n >= 1, d > 0, coefficient*d == power, nxt*n == coefficient*t],
      nxt*(n*d) == power*t)

# With a >= b >= 0, the next AGM gap is at most (a-b)/2. The
# coefficient of the next squared correction doubles, so the tail
# can be bounded by twice the first unused correction.
g, w = z.Reals("g w")
prove("elliptic doubled correction contracts",
      [a >= b, b >= 0, g >= 0, g*g == a*b, w > 0],
      z.And(a+b >= 2*g, w*(a+b-2*g)**2 <= w*(a-b)**2))
# j <= 2p and p <= (2^63-1)/128 or (2^32-1)/16.
j = z.Real("j")
prove("incomplete elliptic sine denominator fits u128",
      [1 <= j, j <= 2**57], 2*j*(2*j+1) < 2**128)
