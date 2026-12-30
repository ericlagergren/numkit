"""Check the trig split identities and error inequalities used in Rust.

The proof uses unbounded integer and real arithmetic. The analytic
series and phase reduction are described in docs/math/certified-trig.md.
"""
import z3 as z


def check(name, hypotheses, conclusion):
    solver = z.Solver()
    solver.set(timeout=10000)
    solver.add(*hypotheses, z.Not(conclusion))
    result = solver.check()
    if result != z.unsat:
        raise RuntimeError(f"{name}: {result}")
    print("PASS", name)


def identity(name, left, right):
    if not z.is_true(z.simplify(z.simplify(left - right, som=True) == 0)):
        raise RuntimeError(name)
    print("PASS", name)


# A block is a transformation of (running sum, current term). Joining
# two blocks changes their common denominator but gives the same sum.
a, b, c, p, q, r, d, e, f, s, t = z.Ints("a b c p q r d e f s t")
identity("split application", (s*d + t*a)*e + t*p*b,
         s*(d*e) + t*(a*e + p*b))
identity("split associativity", (a*e + p*b)*f + p*q*c,
         a*(e*f) + p*(b*f + q*c))

# Check all rotations of the right block. A general complex multiplier
# (x + i*y) applies to its signed numerator (-v + i*w).
re, im, v, w = z.Ints("re im v w")
rotations = [(1, 0), (0, 1), (-1, 0), (0, -1)]
joined = [(re + v, im + w), (re + w, im - v),
          (re - v, im - w), (re - w, im + v)]
for k, ((x, y), (r, t)) in enumerate(zip(rotations, joined, strict=True)):
    identity(f"rotation {k} real", -re - x*v - y*w, -r)
    identity(f"rotation {k} imaginary", im - y*v + x*w, t)

# The alternating sum of decreasing nonnegative terms lies between 0
# and its leading term by induction from the right end of the block.
leading, next_term, tail = z.Reals("leading next_term tail")
check("alternating sum magnitude",
      [0 <= tail, tail <= next_term, next_term <= leading],
      z.And(0 <= leading - tail, leading - tail <= leading))

# Each Taylor term is at most the previous term for a chunk in [0, 1].
# This also orders each even or odd subsequence and bounds its tail.
x, n, previous, following = z.Reals("x n previous following")
check("successive Taylor terms",
      [0 <= x, x <= 1, n >= 1, previous >= 0,
       n * following == x * previous],
      z.And(0 <= following, following <= previous))

# Discarding places before final division gives the same floor. Use the
# identities for quotient and remainder for each step.
q, s, t, r1, r2 = z.Ints("q s t r1 r2")
check("truncate before dividing",
      [q >= 1, s >= 1, t >= 0, 0 <= r1, r1 < q, 0 <= r2, r2 < s],
      z.And(0 <= r1*s + r2, r1*s + r2 < q*s))

# Normalized component values and their approximations lie in [0, 1].
# For each product, the input error is amplified by at most one.
a, b, c, d, ea, eb = z.Reals("a b c d ea eb")
check("product error",
      [0 <= a, a <= 1, 0 <= b, b <= 1, 0 <= c, c <= 1, 0 <= d, d <= 1,
       -ea <= a-c, a-c <= ea, -eb <= b-d, b-d <= eb],
      z.And(-ea-eb <= a*b-c*d, a*b-c*d <= ea+eb))

# Unfold cos(t) = 1 - delta in the scaled reconstruction identities.
s, c, t, delta, scale = z.Ints("s c t delta scale")
identity("sine correction", s*(scale - delta) + c*t,
         s*scale + (c*t - s*delta))
identity("cosine correction", c*(scale - delta) - s*t,
         c*scale - (c*delta + s*t))
check("sine correction subtraction is ordered",
      [s >= 0, c >= 0, t >= 0, 0 <= delta, delta <= scale],
      s*delta - c*t <= s*scale)

u, v, old, chunk, grid, lost = z.Reals("u v old chunk grid lost")
for sign, name in [(1, "sine"), (-1, "cosine")]:
    check(f"{name} reconstruction error",
          [old >= 0, chunk >= 0, -grid <= lost, lost <= grid,
           -old-chunk <= u, u <= old+chunk,
           -old-chunk <= v, v <= old+chunk],
          z.And(-2*old-2*chunk-grid <= u + sign*v - lost,
                u + sign*v - lost <= 2*old+2*chunk+grid))

a, b, error = z.Reals("a b error")
clipped = z.If(a < 0, 0, z.If(a > 1, 1, a))
check("clip in the range of the functions",
      [0 <= b, b <= 1, -error <= a-b, a-b <= error],
      z.And(-error <= clipped-b, clipped-b <= error))

i, n, h, e, w = z.Ints("i n h e w")
# A later window ends at e <= 2h. The maximum term count is
# 1 + floor((w - 1)/h), so (n-1)*h <= w - 1.
check("later window shift capacity",
      [1 <= h, h <= w, 0 < e, e <= 2*h, 1 <= n, (n-1)*h <= w-1],
      e*n <= 4*w)
