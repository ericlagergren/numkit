"""Algebra for adaptive Y and K error enclosures."""

import z3 as z

from odd_rational import prove


x, m, j, ratio = z.Reals("x m j ratio")
prove("Bessel logarithmic tail geometric ratio",
      [x > 0, m >= 1, j >= 0, x <= m+1,
       ratio*(2*(m+j+1))**2 == x**2],
      z.And(ratio > 0, 4*ratio <= 1))

bound, weight = z.Reals("bound weight")
prove("Bessel logarithmic tail harmonic weight",
      [j >= 0, bound >= 1, 0 <= weight, weight <= bound+j],
      weight <= bound*(1+j))
prove("Bessel logarithmic derivative tail weight",
      [m >= 1, j >= 0, bound >= 1, 0 <= weight, weight <= bound*(1+j)],
      1+2*(m+j)*weight <= (1+2*m*bound)*(1+j)**2)

# Differentiating 1/(1-r) gives the finite-limit generating function
# (1+r)/(1-r)^3 for squared indices (j+1)^2.
r, sum_value = z.Reals("r sum_value")
prove("Bessel logarithmic tail sum fits three leading bounds",
      [r == z.Q(1, 4), sum_value*(1-r)**3 == 1+r],
      z.And(27*sum_value == 80, sum_value < 3))

k, n = z.Reals("k n")
coefficient = 4*n**2-(2*k-1)**2
prove("Bessel Laplace coefficient is negative at order zero",
      [n == 0, k >= 1], coefficient < 0)
prove("Bessel Laplace coefficient signs at order one",
      [n == 1, z.Or(k == 1, k >= 2)],
      z.If(k == 1, coefficient > 0, coefficient < 0))

# Completing the square in exp(-xt^2/2+nt) adds n^2/(2x).
prove("Bessel K large argument exponential decay",
      [x >= 1, 0 <= n, 2*n <= x],
      -8*x*x+4*n*n <= -7*x*x)

etiny, log_three, log_ten = z.Reals("etiny log_three log_ten")
prove("Bessel K underflow cutoff",
      [etiny <= 0, x >= 4*(2-etiny), 0 < log_three, log_three < log_ten, log_ten < 3],
      log_three-7*x/8 < (etiny-1)*log_ten)

# Clear the geometric denominators of the bounds on F-L and G-1.
log_magnitude, weighted_log = z.Reals("log_magnitude weighted_log")
prove("Bessel Y small argument starting signs",
      [0 < r, r <= z.Q(1, 40000), log_magnitude >= 1],
      log_magnitude*r*(1-r)+r < log_magnitude*(1-r)**2)
prove("Bessel Y small argument starting magnitude",
      [0 < x, x <= z.Q(1, 100), 0 < r, r <= z.Q(1, 40000),
       0 < weighted_log, weighted_log <= z.Q(11, 100)],
      2*(weighted_log*(1-r)+x*r) < (1-r)**2)
prove("Bessel Y small argument derivative magnitude",
      [0 < r, r <= z.Q(1, 40000), 0 < weighted_log, weighted_log <= z.Q(11, 40000)],
      2*(r*(1-r)**2+2*weighted_log*(1-r)+2*r*(1+r)) < (1-r)**3)
previous, current = z.Reals("previous current")
prove("Bessel Y small argument order growth",
      [0 < x, x < 1, n >= 1, 0 < previous, previous <= current],
      2*n*current-x*previous > current)
