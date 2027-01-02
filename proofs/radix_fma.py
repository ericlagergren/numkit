"""Arithmetic contracts for the signed Decimal FMA prefix in owned/fma.rs."""
import z3 as z


def prove(name, assumptions, result):
    s = z.Solver()
    s.set(timeout=12000)
    s.add(*assumptions)
    if s.check() != z.sat:
        raise ValueError(name + ": inconsistent or undecided premises")
    s.add(z.Not(result))
    verdict = s.check()
    if verdict != z.unsat:
        raise ValueError(name + ": " + str(s.model() if verdict == z.sat else s.reason_unknown()))
    print("PASS", name, flush=True)


# Work in units of the retained product prefix. The product tail is
# known exactly as zero or nonzero. A deferred addend may still be zero.
x, y, step, rem = z.Reals("product_tail addend_tail step rem")
p, a, known, sub, rev = z.Bools("sticky maybe_addend known subtract reversed")
inputs = [0 <= x, x < 1, 0 <= y, y < 1, p == (x > 0),
          z.Implies(y > 0, a), z.Implies(known, a == (y > 0)),
          z.Implies(rev, sub)]
px, ay = z.If(p, 1, 0), z.If(a, 1, 0)
signed = z.If(sub, x - y, x + y)
error = z.If(rev, -signed, signed)
below = z.If(rev, px, z.If(sub, ay, 0))
above = z.If(rev, ay, z.If(sub, px, px + ay))
direct = z.And(below == 0, above <= 1, z.Or(above == 0, p, z.And(known, a)))
prove("direct fused prefix has the reported sticky bit", inputs + [direct],
      z.And(0 <= error, error < 1, (error > 0) == (above != 0)))

# In the other case m is the integer magnitude before adding error.
# A positive residue puts m away from the lower boundary. A discarded
# fraction cannot attain its upper bound, so equality in either margin
# check is safe. The two values occupy the same *open* cell.
inside = [0 < rem, rem < step, rem >= below, rem + above <= step]
prove("fused magnitude stays strictly inside its cell", inputs + inside,
      z.And(rem + error > 0, rem + error < step))

# The step divides both the radix and a half unit at the precision cut.
# Above 19 discarded digits, 5*10^(cut-1) is a multiple of B itself.
# Any additional Etiny cut multiplies that half unit by a power of ten.
B = 10**19
for cut in range(1, 21):
    half = 5 * 10**(cut - 1)
    unit = half if cut <= 19 else B
    if B % unit or half % unit or unit - 1 + 2 >= 2**64:
        raise ValueError("invalid fused cell or word overflow")

# A precision or Etiny midpoint, integer grid point, or change of
# adjusted exponent is a multiple of step. No such boundary separates
# m from the perturbed magnitude. Use the integer index difference j
# between a boundary and the bottom of this cell.
j = z.Int("boundary_index")
prove("fused witness preserves both sides of every grid boundary",
      inputs + inside,
      z.Or(z.And(rem < j * step, rem + error < j * step),
           z.And(rem > j * step, rem + error > j * step)))
