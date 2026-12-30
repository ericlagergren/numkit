"""Binary splitting of the positive central erf series for 0 <= x*x <= 1."""

import z3 as z

from odd_rational import prove


# The body of the series is exp(z(1-v^2)) integrated from 0 to 1,
# where z=c/d=x^2. Integration by parts gives I_n=(2n)/(2n+1)*I_(n-1).
# Verify the recurrence after multiplying by each Taylor coefficient.
n, c, d, z_value, odd = z.Reals("n c d z_value odd")
prove("erf central term ratio",
      [n >= 1, d > 0, 0 <= z_value, z_value <= 1, d*z_value == c, odd == 2*n+1],
      z.And(odd*d > 0, (2*c)*odd == (2*z_value)*(odd*d)))

# Each split stores P=(2c)^length and Q=product of the odd divisors.
# The relative sum is T/(Q*D), with D=d^length. A leaf stores T=P.
pl, dl, dr, ql, qr, left, right, shift = z.Reals(
    "pl dl dr ql qr left right shift")
tl, tr = left*ql*dl, right*qr*dr
p = shift*ql*dl
merged = tl*qr*dr+p*tr
common = ql*qr*dl*dr
prove("erf split merge relative sums", [],
      z.simplify(merged-common*(left+shift*right), som=True) == 0)
leaf = z.Real("leaf")
prove("erf split leaf",
      [0 < d, odd == 2*n+1, n >= 1, leaf*odd == 2*z_value, d*z_value == c],
      z.And(odd*d > 0, leaf*(odd*d) == 2*c))

# For n>=1, 2z/(2n+1) <= 1/n, and the n=1 factor is <= 2/3.
# Quotients shown with their positive denominators cleared.
prove("erf tail first ratio sharper bound",
      [0 <= z_value, z_value <= 1, 3*leaf == 2*z_value],
      z.And(0 <= leaf, 3*leaf <= 2))
prove("erf tail factorial majorant",
      [0 <= z_value, z_value <= 1, n >= 1],
      2*z_value*n <= 2*n+1)
prove("erf tail subsequent geometric ratio",
      [0 <= z_value, z_value <= 1, n >= 3],
      6*z_value <= 2*n+1)
# When the first omitted index m is at least 2, the previous
# bounds give term*m! <= 2/3 and tail <= 3*term/2.
term, factorial, tail, scale = z.Reals("term factorial tail scale")
prove("erf tail fits one working unit",
      [0 <= term, 0 < scale, scale <= factorial,
       3*term*factorial <= 2, 0 <= tail, 2*tail <= 3*term],
      scale*tail <= 1)

# Monotone positive terms allow the endpoint series to be run
# at the exact rational endpoints of the input-square enclosure.
lo, hi, next_term = z.Reals("lo hi next_term")
prove("erf term monotonicity in square",
      [0 <= lo, lo <= hi, 0 <= term, term <= next_term],
      term*lo <= next_term*hi)

# If decimal scaling discards before division, the first quotient
# p and the divisor Q are integers, so p < (f+1)*Q entails
# p+1 <= (f+1)*Q. The combined floor equals f.
p, f, numer, base, q = z.Reals("p f numer base q")
prove("erf split staged floor",
      [0 < base, 0 < q, p*base <= numer, numer < (p+1)*base,
       f*q <= p, p+1 <= (f+1)*q],
      z.And(f*q*base <= numer, numer < (f+1)*q*base))

scaled_sum = z.Real("scaled_sum")
prove("erf split floor and upper tail allowance",
      [f <= scaled_sum, scaled_sum < f+1, 0 <= tail, tail <= 1],
      z.And(f <= scaled_sum+tail, scaled_sum+tail < f+2))
