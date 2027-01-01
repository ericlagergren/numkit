"""Algebraic checks for the first-kind Bessel tail and range bounds."""

import z3 as z

from odd_rational import prove


n, k, j, x, r = z.Reals("n k j x r")
prove("First-kind series geometric tail",
      [n >= 0, k >= 1, j >= 0, x > 0, x*x <= 2*k*(k+n),
       4*(k+j)*(k+j+n)*r == x*x],
      z.And(r > 0, r <= z.Q(1, 2)))
prove("First-kind series normalized growth",
      [n >= 0, k >= 1, x > 0, 4*k*(k+n)*r == x*x],
      4*k*(n+1)*r <= x*x)

# For the tilted Hankel remainder, a=n+1/2, alpha=n-1/2.
# Use -log(1-z) <= 2z on [0,1/2].
q, a = z.Reals("q a")
prove("First-kind Hankel remainder tilt",
      [n >= 1, k >= 1, k + 1 <= n, a == n + z.Q(1, 2), x >= 8*(n+1),
       16*x >= n*n, 4*x*q == n-z.Q(1, 2)-k],
      z.And(0 < q, q < z.Q(1, 2), 2*(a+k)*q <= 8))

# For k<=2(p+8), the coefficient ratio is bounded by
# n²/(2kx)+k/(2x) <= 8+1/32 < 9.
p = z.Real("p")
prove("First-kind modified coefficient growth",
      [n >= 0, p >= 1, 1 <= k, k <= 2*(p+8),
       x >= 32*(n+p+8), 16*x >= n*n,
       2*k*x*r == n*n+k*k],
      r < 9)

# For t>=x, the polynomial tail is bounded by
# 2^(n+1) 2*18^N exp(-x/2). Use log(2)<1, log(18)<3,
# and log(10)<3. The actual integral tail is smaller.
prove("First-kind modified remote tail",
      [n >= 0, p >= 1, k >= 1, k <= 2*(p+8), x >= 32*(n+p+8)],
      n+3+3*k-x/2 < -3*(p+5))

# k=floor(x/3); AM-GM applies to k! and (n+k)! separately.
emax = z.Real("emax")
prove("First-kind modified overflow term",
      [n >= 0, x >= 16*(n+1), x/3-1 < k, k <= x/3],
      z.And(k > 0, 5*(n+k+1) < 2*x, n+2*k > 2*x/3-2))
prove("First-kind modified overflow threshold",
      [emax >= 0, x >= 4*(emax+3)],
      3*x/5-z.Q(9, 5) > z.Q(12, 5)*(emax+1))

etiny = z.Real("etiny")
prove("First-kind large-order underflow threshold",
      [etiny <= 0, n >= 16*(2-etiny)],
      -3*n/16 < 3*(etiny-1))
