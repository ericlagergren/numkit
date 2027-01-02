"""Local bounds for normalized products in coeff/radix/prefix.rs."""
import z3 as z


def prove(name, pre, claim):
    solver = z.SolverFor("QF_NRA")
    solver.set(timeout=10000)
    solver.add(*pre)
    if solver.check() != z.sat:
        raise ValueError(name + " has no witness")
    solver.add(z.Not(claim))
    answer = solver.check()
    if answer != z.unsat:
        detail = solver.model() if answer == z.sat else solver.reason_unknown()
        raise ValueError(f"{name}: {detail}")
    print("PASS", name, flush=True)


# The normalized inputs are a*B+b+e and c*B+d+f. Overapproximate
# integer digits by reals. All bounds use the true last digit B-1.
B = 10**19
a, b, c, d, e, f = z.Reals("a b c d e f")
inputs = [B//10 <= a, a < B, B//10 <= c, c < B,
          0 <= b, b <= B-1, 0 <= d, d <= B-1,
          0 <= e, e < 1, 0 <= f, f < 1]
error = a*f + c*e + (b+e)*(d+f)/B
prove("normalized product decomposition", inputs,
      (a*B+b+e)*(c*B+d+f) == ((a*c)*B + a*d + b*c + error)*B)
prove("omitted column upper bound", inputs,
      z.And(error >= 0, error < a+c+B))
prove("zero error characterizes an exact prefix", inputs,
      (error == 0) == z.And(e == 0, f == 0, z.Or(b == 0, d == 0)))

# u and v are the next full words of the two inputs.
u, v, low = z.Reals("u v low")
column = a*v+c*u+b*d
words = inputs + [0 <= u, u < B, 0 <= v, v < B]
prove("refinement column fits u128", words, column < 2**128)
# Decompose error - low into the floor residue, the remaining
# fractions of the high words and the cross terms of the tails.
tail = b*f+d*e+e*f
prove("refinement error decomposition", words,
      B*(error-low) == column-B*low + a*(B*f-v) + c*(B*e-u) + tail)
prove("cross terms of the tails", inputs, z.And(tail >= 0, tail < 2*B))
phi, alpha, beta, rest = z.Reals("phi alpha beta rest")
prove("next column leaves fewer than five units",
      [0 <= phi, phi < B, 0 <= alpha, alpha < 1, 0 <= beta, beta < 1,
       0 <= a, a < B, 0 <= c, c < B, 0 <= rest, rest < 2*B],
      z.And(0 <= phi+a*alpha+c*beta+rest, phi+a*alpha+c*beta+rest < 5*B))

# One cell is 100B or 1000B. The initial residue includes the low
# cross-column remainder. Refinement must exclude an exact boundary.
r, width, err, limit = z.Reals("r width err limit")
cell = [width >= 100*B, 0 <= r, r < width, 0 <= err, err < limit, limit <= 3*B]
prove("first guard cannot carry", cell + [r+limit <= width], r+err < width)
second = cell + [r+limit > width, low <= err, err < low+5]
prove("refined guard remains strictly inside cell", second + [r+low+5 <= width],
      z.And(0 < r+err, r+err < width))
prove("refined guard crosses exactly one edge", second + [r+low > width],
      z.And(width < r+err, r+err < 2*width))

# certified_fma_guard in decimal/arithmetic/destination/allocated.rs.
# At the 38-digit head scale the product omits (r + E)/B.
prove("product head loses fewer than four units",
      [0 <= r, r < B, 0 <= err, err < 3*B], z.And(0 <= r+err, r+err < 4*B))
s, ep, eq = z.Reals("s ep eq")
align = [s >= 10, 0 <= r, r <= s-1, 0 <= ep, ep < 4, 0 <= eq, eq < 1]
prove("one or more decimal shifts of product and addend", align,
      z.And(r+ep < 2*s, r+eq < s))
p, q, t = z.Reals("p q t")
heads = [0 <= p, p < B**2, 0 <= q, q < B**2, 0 < t, t <= 4,
         0 <= ep, ep < t, 0 <= eq, eq < 1]
x, y = p+ep, q+eq
prove("same sign enclosure fits u128", heads,
      z.And(p+q <= x+y, x+y < p+t+q+1, p+t+q+1 < 2**128))
prove("product dominates with opposite signs", heads + [p > q+1],
      z.And(0 < p-(q+1), p-(q+1) < x-y, x-y < p+t-q))
prove("addend dominates with opposite signs", heads + [q > p+t],
      z.And(0 < q-(p+t), q-(p+t) < y-x, y-x < q+1-p))

# For either parity of cell, establish a strictly nonzero remainder
# and its position relative to the midpoint at the retained precision.
base, unit, lo, hi, value = z.Reals("base unit lo hi value")
for parity, label in [(0, "below"), (1, "above")]:
    start = base + parity*5*unit
    inside = [unit > 0, lo <= value, value <= hi,
              lo-start > 0, (lo-start)+(hi-lo) < 5*unit]
    rem = value-base
    prove("strict FMA cell " + label + " midpoint", inside,
          z.And(rem > 0, rem < 10*unit, rem > 5*unit if parity else rem < 5*unit))

# Split-word FMA refinement in decimal/arithmetic/destination/fma_retry.rs.
# For a partial-word shift, s is a power of ten dividing B. Decompose
# each piece by s. The low word after the shift is r*(B/s) + lq.
h, lq, lr, step = z.Reals("h lq lr step")
partial = [s >= 10, step >= 1, s*step == B, 0 <= r, r <= s-1,
           0 <= lq, lq <= step-1, 0 <= lr, lr < s]
shifted_low = r*step + lq
prove("shift within a word preserves the floor", partial,
      z.And(0 <= shifted_low, shifted_low < B,
            (h*s+r)*B + lq*s+lr == (h*B+shifted_low)*s + lr))
# When shifting a whole word plus a factor s, the trailing remainder
# r*B + low must stay below the divisor s*B.
prove("shift across a word discards only a fraction",
      [s >= 1, 0 <= r, r <= s-1, 0 <= low, low < B],
      z.And((h*s+r)*B + low == h*(s*B) + (r*B+low), 0 <= r*B+low, r*B+low < s*B))
prove("shifted retry loses fewer than two product units",
      [s >= 10, 0 <= r, r <= s-1, 0 <= ep, ep < 5], z.And(0 <= r+ep, r+ep < 2*s))

# The Euclidean remainder is in [0,B). Both the low sum and the
# negative low difference fit i128, even if two borrows are required.
carry, residue = z.Reals("carry residue")
prove("retry preserves magnitude across carries and borrows",
      [0 <= h, h <= 2*B**2, -B-4 <= low, low <= 4*B-1,
       0 <= residue, residue <= B-1, low == carry*B+residue, h+carry >= 0],
      z.And(-2**127 <= low, low < 2**127, -3 < carry, carry < 4,
            h+carry < 2**128, (h+carry)*B+residue == h*B+low))
# P and Z are the full lower estimates on the 57-digit grid. Bound the
# signed difference after reflecting it, using slack t+1 in both cases.
retry = [0 <= p, 0 <= q, 0 < t, t <= 5, 0 <= ep, ep < t, 0 <= eq, eq < 1]
prove("retry sum slack", retry, z.And(0 <= x+y-(p+q), x+y-(p+q) < t+1))
prove("retry difference slack in either direction", retry,
      z.And(0 < x-y-(p-q-1), x-y-(p-q-1) < t+1,
            0 < y-x-(q-p-t), y-x-(q-p-t) < t+1))

# Each branch obtains an exact quotient and offset in half-ulp units.
# The strict-cell lemmas above then apply with the refined unit.
piece = [0 <= low, low <= B-1, 0 <= q]
prove("retry cell with a full head", piece + [1 <= unit, unit <= 10**4, 0 <= r, r <= 5*unit-1],
      z.And((q*5*unit+r)*B+low == q*(5*unit*B)+(r*B+low),
            0 <= r*B+low, r*B+low < 5*unit*B, 5*unit*B+6 < 2**128))
prove("retry cell after appending low digits",
      [s >= 10, step >= 1, s*step == B, 0 <= lr, lr < step,
       0 <= lq, lq < s, 0 <= r, r <= 4, h*s+lq == 5*q+r],
      z.And(h*B+lq*step+lr == q*(5*step)+(r*step+lr),
            0 <= r*step+lr, r*step+lr < 5*step))
