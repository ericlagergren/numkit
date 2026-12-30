"""Polynomial obligations for the logarithm prefix and residual enclosures."""

import z3 as z

from odd_rational import prove


mantissa, previous, current, unit = z.Reals("mantissa previous current unit")
# Nested prefixes use a finer grid containing the previous grid.
# previous is a point on the finer grid, and current is the last such
# point no larger than mantissa. If current < previous, their separation
# must be at least one finer unit.
prove("log burst nested prefix monotonicity",
      [unit > 0, current <= mantissa, mantissa < current+unit,
       previous <= mantissa, z.Or(current >= previous, previous >= current+unit)],
      previous <= current)

# For a>=b>0 and z=(a-b)/(a+b), a/b=(1+z)/(1-z).
argument, coarse_unit = z.Reals("argument coarse_unit")
prove("log burst quotient identity",
      [1 <= previous, previous <= current, argument*(current+previous) == current-previous],
      z.And(0 <= argument, argument < 1,
            current*(1-argument) == previous*(1+argument)))
prove("log burst chunk argument bound",
      [1 <= previous, previous <= current, current < 2, current-previous < coarse_unit,
       argument*(current+previous) == current-previous],
      z.And(0 <= argument, 3*argument <= 1, 2*argument < coarse_unit))

# Consecutive quotients multiply to mantissa/current. Log converts the
# identity into a sum. Discarded tail contributes at most a grid unit
# since 1/t <= 1 throughout the integral from current to mantissa.
quotient, tail = z.Reals("quotient tail")
prove("log burst telescoping step",
      [1 <= previous, 1 <= current, mantissa >= current,
       quotient*previous == current, tail*current == mantissa],
      (quotient*tail)*previous == mantissa)
slope = z.Real("slope")
prove("log burst terminal Lipschitz bound",
      [slope >= 1, tail*slope == 1],
      z.And(0 <= tail, tail <= 1))
prove("log burst terminal widening",
      [1 <= current, current <= mantissa, mantissa < current+unit,
       0 <= tail, tail <= mantissa-current],
      tail < unit)
lo, hi, part, acc_lo, acc_hi, acc = z.Reals("lo hi part acc_lo acc_hi acc")
prove("log burst double each kernel interval",
      [lo <= part, part <= hi, acc_lo <= acc, acc <= acc_hi],
      z.And(acc_lo+2*lo <= acc+2*part, acc+2*part <= acc_hi+2*hi))

# Bound m/exp(y) by dividing a positive m by the appropriate
# exponential endpoints. q_lower and q_upper include any division
# rounding through inequalities in the indicated directions.
e_lo, e, e_hi, q_lower, q, q_upper = z.Reals("e_lo e e_hi q_lower q q_upper")
prove("log residual directed quotient",
      [mantissa >= 1, 0 < e_lo, e_lo <= e, e <= e_hi, q*e == mantissa,
       q_lower*e_hi <= mantissa, mantissa <= q_upper*e_lo],
      z.And(q_lower <= q, q <= q_upper))

# Bound the derivative of log(1+t) between the two endpoint
# derivatives, then integrate from t=0 to t=r with orientation.
r, t, derivative = z.Reals("r t derivative")
prove("log residual derivative for positive r",
      [r >= 0, 0 <= t, t <= r, derivative*(1+t) == 1],
      z.And(0 < derivative, (1+r)*derivative >= 1, derivative <= 1))
prove("log residual derivative for negative r",
      [-1 < r, r <= t, t <= 0, derivative*(1+t) == 1],
      z.And(1 <= derivative, (1+r)*derivative <= 1))
lower, upper, bound = z.Reals("lower upper bound")
prove("log residual correction interval",
      [-1 < lower, lower <= r, r <= upper, bound*(1+lower) == lower],
      z.And(bound*(1+r) <= r, r <= upper))

correction = z.Real("correction")
prove("log residual quadratic error identity",
      [-1 < r, correction*(1+r) == r],
      z.And((r-correction)*(1+r) == r**2, r >= correction))

# If z < 2^-k, its seventeenth power is below one grid unit.
# Here k = floor(bits / 16) and the normalized bit length difference
# is at least k+1. The recurrence rounds down at each multiplication.
bits, k, remainder = z.Reals("bits k remainder")
prove("log near-one direct series exponent",
      [bits >= 4096, bits == 16*k+remainder, 0 <= remainder, remainder < 16],
      17*k > bits)
power, square, z2, exact_power, rounded = z.Reals("power square z2 exact_power rounded")
prove("log near-one downward power step",
      [0 <= power, power <= exact_power, 0 <= square, square <= z2,
       0 <= rounded, rounded <= power*square],
      rounded <= exact_power*z2)
