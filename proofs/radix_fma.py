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

# Cancellation retry in high/difference.rs. After d diagonals, the
# first retained column f is n+m-1-d. The alternating prefix lengths
# split omitted terms into a low rectangle and two sets of partial rows.
max_depth = 7
n, m, d, u, v = z.Ints("n m depth u v")
l, r = (d + 1) / 2, 1 + d / 2
a, b = n - l, m - r
f = n + m - 1 - d
shape = [n >= 12, m >= 12, 1 <= d, d <= max_depth]
prove("refined cut owns each omitted term once",
      shape + [0 <= u, u < n, 0 <= v, v < m, u + v < f],
      z.And(a + b == f, 0 < a, a < n, 0 < b, b < m,
            z.PbEq([(z.And(u < a, v < b), 1), (u >= a, 1), (v >= b, 1)], 1),
            z.Implies(u + v == f - 1, z.Xor(u >= a, v >= b))))
prove("refined bound adds one alternating digit and fits",
      shape + [d >= 2],
      z.And(l == d / 2 + d % 2, r == 1 + (d - 1) / 2 + (1 - d % 2),
            1 + (l + r) * (B - 1) < 2**128))

# The uncarried column has d terms. Both retained prefixes are below
# limit = B^(d+1), from the product width and the addend's adjusted
# exponent check. The active slice has one more word for carries.
p_prefix, z_prefix, limit, column, prefix_bound = z.Ints(
    "product_prefix addend_prefix prefix_limit column prefix_bound")
start = max_depth - d
width = max_depth + 2
distance = z.Abs(p_prefix - z_prefix)
prove("refined column and interval fit the workspace",
      shape + [limit >= B**2, 0 <= p_prefix, p_prefix < limit,
               0 <= z_prefix, z_prefix < limit, 0 <= column,
               column <= d * (B - 1)**2,
               1 <= prefix_bound, prefix_bound <= 1 + (l + r) * (B - 1)],
      z.And(0 <= start, start + 2 < width, width - start == d + 2,
            column / B < B**2, prefix_bound < B**2,
            distance + 1 < B * limit, distance + prefix_bound < B * limit))

# The omitted low rectangle contributes less than one unit at this
# cut. Each prefix digit multiplies a fraction of the opposite operand.
acc, bound, digit, frac = z.Reals("acc bound digit frac")
prove("refined residual starts below one",
      [0 <= x, x < 1, 0 <= y, y < 1], z.And(0 <= x * y, x * y < 1))
prove("refined residual grows by at most one prefix digit",
      [0 <= acc, acc < bound, 0 <= digit, digit < B, 0 <= frac, frac < 1],
      z.And(0 <= acc + digit * frac, acc + digit * frac < bound + digit))

# In the next column, each old prefix digit occurs at most once,
# since its index fixes the opposite index. Thus column is bounded
# by the sum of the old prefix digits times B-1. One more prefix
# digit contributes to the next bound, and one addend digit is read.
w = z.Real("difference")
addend_digit, new_digit = z.Ints("addend_digit new_bound_digit")
next_w = B * w + column - addend_digit
next_bound = prefix_bound + new_digit
exact = w + acc - y
next_exact = next_w + (B * acc - column) - (B * y - addend_digit)
prove("refined interval nests and narrows at the next diagonal",
      [1 <= prefix_bound, 0 <= column, column <= (prefix_bound - 1) * (B - 1),
       0 <= addend_digit, addend_digit < B, 0 <= new_digit, new_digit < B],
      z.And(next_exact == B * exact, B * (w - 1) <= next_w - 1,
            next_w + next_bound <= B * (w + prefix_bound),
            next_bound + 1 < B * (prefix_bound + 1)))

# Reflection swaps the margins. Cell width is five times the place
# value of the first guard digit.
g, bottom = z.Reals("guard_place bottom")
lo = z.If(w < 0, -w - bound, w - 1)
hi = z.If(w < 0, -w + 1, w + bound)
mag = z.If(w < 0, -exact, exact)
witness = bottom + 2 * g

# A borrow or a zero lower endpoint after reflection means the
# signed interval contains zero. The retry tests this at depth five.
contains_zero = z.And(w - 1 <= 0, 0 <= w + bound)
prove("refined zero check catches exact cancellation",
      [0 <= acc, acc < bound, 0 <= y, y < 1],
      z.And((lo <= 0) == contains_zero,
            z.Implies(exact == 0, z.And(w - 1 < 0, 0 < w + bound, lo < 0))))

prove("refined difference and witness share a sign and open cell",
      [0 <= acc, acc < bound, 0 <= y, y < 1, g > 0, bottom >= 0,
       bottom < lo, hi < bottom + 5 * g],
      z.And((exact < 0) == (w < 0), lo < mag, mag < hi,
            bottom < witness, witness < bottom + 5 * g))
