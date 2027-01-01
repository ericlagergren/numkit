"""Precision growth and the small-constant bound in measured complex series."""

import z3 as z

from odd_rational import prove


p, guard, maximum = z.Ints("p guard maximum")
work = p + guard
prove("measured complex guarded context preserves requested precision",
      [p >= 1, guard >= 0, p <= maximum - guard],
      z.And(p <= work, work <= maximum))
prove("measured complex guarded context rejects a sum outside capacity",
      [p >= 1, guard >= 0, p > maximum - guard],
      work > maximum)

adjusted = z.Int("adjusted")
scale = (p + 3) / 2  # ceil((p + 2)/2)
extra = z.If(adjusted < 0, -adjusted, 0)
prove("measured complex tiny threshold square has a wide signed exponent",
      [p >= 1, p <= (2**63-1) // 128],
      z.And(2 * scale >= p + 2, 2 * scale <= p + 3, 2 * scale <= 2**63 - 1))
prove("measured complex cancellation guard follows the input scale",
      [p >= 1, adjusted >= -scale],
      z.And(0 <= extra, extra <= scale, p + 24 + extra <= p + scale + 24))

r, tau2 = z.Reals("r tau2")
# For |z|^2 <= 8 tau^2 <= 1/2, the modulus of atanh'(z)-1
# is bounded by |z|^2/(1-|z|^2). Clear the positive denominator.
prove("measured complex tiny inverse tangent derivative bound",
      [0 <= r, r <= 8 * tau2, 8 * tau2 <= z.RealVal("1/2")],
      z.And(1 - r > 0, r <= 16 * tau2 * (1 - r)))
