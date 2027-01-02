"""Arithmetic used by the reflected zeta enclosure."""

import z3 as z

from odd_rational import prove

# The Dirichlet tail after k is k * k^(-t) / (t-1).
# Use the early exit only when the term is below 10^(-p-3).
k, t, unit, term, tail = z.Reals("k t unit term tail")
prove("zeta reflection early Dirichlet tail",
      [2 <= k, k <= 100, t >= 2, unit > 0,
       0 <= term, term < unit/100, 0 <= tail, tail*(t-1) <= k*term],
      tail < unit)

# At k=100, a shift of one in t buys two decimal places.
p, half = z.Ints("p half")
prove("zeta reflection Dirichlet tail exponent",
      [p >= 1, 2*half >= p, 2*half <= p+1, t >= half+2],
      2*(1-t) <= -p-2)

# For t > 4(p+8), 2^t > 16^(p+8) > 10^(p+8).
# Growth of the comparison follows from this induction step.
a, b = z.Reals("a b")
prove("zeta reflection four bits per decimal digit",
      [a >= b, b > 0], 16*a > 10*b)
prove("zeta reflection remote Dirichlet tail",
      [t >= 3, unit > 0, 0 <= term, term < unit/10**7,
       0 <= tail, tail*(t-1) <= term*(t+1)],
      tail < unit)

# Check precision arithmetic for the supported word widths.
for bits, cap in [(32, (2**32-1)//16), (64, (2**63-1)//128)]:
    guard, extra, work = z.Ints("guard extra work")
    prove(f"zeta reflection workspace on {bits}-bit targets",
          [1 <= p, p <= cap, guard == 32, 0 <= extra, extra <= 17,
           work == p+guard+extra],
          z.And(work < 2**bits, 4*work+64 < 2**64, 2*work < 2**bits))
