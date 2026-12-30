"""Integer prefix angle identities and directed arctangent enclosures."""

import z3 as z

from odd_rational import prove


x, current, previous, fine_unit = z.Reals("x current previous fine_unit")
prove("atan burst nested prefix monotonicity",
      [fine_unit > 0, current <= x, x < current+fine_unit, previous <= x,
       z.Or(current >= previous, previous >= current+fine_unit)],
      previous <= current)

# With a and b aligned to scale S, t=(a/S-b/S)/(1+a*b/S^2).
a, b, scale, t = z.Reals("a b scale t")
prove("atan burst scaled difference argument",
      [0 < scale, a == scale*current, b == scale*previous,
       t*(scale**2+a*b) == (a-b)*scale],
      t*(1+current*previous) == current-previous)
prove("atan burst reduced argument",
      [0 <= previous, previous <= current, 2*current <= 1,
       t*(1+current*previous) == current-previous],
      z.And(0 <= t, t <= current-previous, 2*t <= 1))
prove("atan burst tangent addition reconstructs the prefix",
      [0 <= previous, previous <= current, 2*current <= 1,
       t >= 0, t*(1+current*previous) == current-previous],
      z.And(1-t*previous > 0, current*(1-t*previous) == previous+t))

# The previous line certifies the tangent addition/difference
# identity on the domain of the principal branch. Slope <= 1
# suffices to cover a final discarded binary fraction by one unit.
derivative = z.Real("derivative")
prove("atan burst terminal Lipschitz bound",
      [derivative*(1+x**2) == 1],
      z.And(0 < derivative, derivative <= 1))
lo, hi, prefix, tail, unit = z.Reals("lo hi prefix tail unit")
prove("atan burst terminal widening",
      [lo <= prefix, prefix <= hi, current <= x, x < current+unit,
       0 <= tail, tail <= x-current],
      z.And(lo <= prefix+tail, prefix+tail < hi+unit))

# Convert a binary enclosure to decimal fixed-point by directed
# integer division of the endpoints scaled by the decimal unit.
value, grid, lower, upper = z.Reals("value grid lower upper")
prove("atan burst outward decimal conversion",
      [0 < scale, grid >= 0, lo <= value, value <= hi,
       lower*scale <= lo*grid, hi*grid <= upper*scale],
      z.And(lower*scale <= value*grid, value*grid <= upper*scale))
