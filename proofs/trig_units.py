"""Full-turn conversion workspace and the distance to a rational angle."""

import z3 as z

from odd_rational import prove


p, digits = z.Reals("p digits")
extra = z.If(digits > p, digits - p, 0)
work = p + extra + 32
prove("turn conversion keeps residue and destination digits",
      [p >= 1, digits >= 1],
      z.And(work == z.If(digits > p, digits, p) + 32,
            work >= digits + 32, work >= p + 32))

# The numerator is twice the residue. The division scales it by w+1
# plus the denominator digits minus the numerator digits. Inverse scaling
# uses an angle coefficient with at most w digits and a coefficient 5u.
num_digits, unit_digits, angle_digits, u = z.Reals("num_digits unit_digits angle_digits u")
shift = work + 1 + unit_digits - num_digits
prove("turn conversion coefficient budget",
      [p >= 1, digits >= 1, 1 <= num_digits, num_digits <= digits+1,
       1 <= unit_digits, unit_digits <= 20, 1 <= angle_digits, angle_digits <= work,
       1 <= u, u <= 2**64-1],
      z.And(shift > 0, num_digits + shift <= work + 21,
            digits + 2 <= work, angle_digits + 20 <= work + 21, 5*u < 10**20))

# Widths use Context::MAX_PRECISION. The main kernel starts with another
# 16 places, which can require a doubled decimal scale and binary offsets.
for bits, max_p in [(32, (2**32-1)//16), (64, (2**63-1)//128)]:
    kernel = work + 16
    prove(f"turn conversion offsets fit on {bits}-bit targets",
          [p >= 1, digits >= 1, work <= max_p],
          z.And(work + 21 < 2**bits, 2*kernel < 2**bits,
                4*(kernel+1) < 2**bits, 8*(kernel+1) < 2**bits,
                2*kernel < 2**63))

# A nonzero distance from k/4 half turns has numerator at least one
# integer lattice step after writing (8r - ku)/(4u). That step is
# min(1, 10^e) when the exact decimal residue has exponent e.
unit, step, gap, error = z.Reals("unit step gap error")
prove("turn conversion guard preserves the side of a lattice point",
      [0 < unit, unit <= 10**19, 1 <= u, u <= 2**64-1,
       step == z.If(unit < 1, unit, 1), 4*u*gap >= step,
       0 <= error, error*u*10**31 <= 2*unit],
      error < gap)

# The guarded inverse picks the side of a nearby rational angle. The
# positive full-turn scale cannot reverse this strict ordering.
angle, rounded, axis, scale = z.Reals("angle rounded axis scale")
prove("turn conversion scaling preserves a strict side",
      [scale > 0],
      z.And(z.Implies(z.And(rounded <= angle, angle < axis), rounded*scale < axis*scale),
            z.Implies(z.And(rounded >= angle, angle > axis), rounded*scale > axis*scale)))
