"""Arithmetic bounds for the leading-product certificates in owned/high.rs."""
import z3 as z

B = 10**19


def prove(name, assumptions, result):
    solver = z.Solver()
    solver.add(*assumptions)
    if solver.check() != z.sat:
        raise RuntimeError(name + ": inconsistent assumptions")
    solver.add(z.Not(result))
    if solver.check() != z.unsat:
        raise RuntimeError(name)
    print("PASS", name)


# At retained width t = h+4 (counting the carry), the next missing
# diagonal has t slots when zero-extended. Two endpoints use the actual
# leading words a and b. In units of this diagonal the remaining tail
# has the same bound at t+1. The finite tail ends at zero, strictly
# below that bound, so the induction preserves a strict inequality.
a, b, t, tail, column = z.Reals("a b t tail column")


def bound(t):
    return (t-2)*(B-1) + a + b + 1


tops = [1 <= a, a < B, 1 <= b, b < B, t >= 5]
prove("flat omitted diagonal induction",
      tops + [0 <= column, column <= (t-2)*(B-1)**2 + (a+b)*(B-1),
              0 <= tail, tail < bound(t+1)],
      column + tail < B*bound(t))
prove("flat carry budget fits two guard words", tops + [t <= 68],
      z.And(0 < bound(t), bound(t) < B*B, B*B < 2**128))
guard = z.Real("guard")
prove("flat guard equality excludes a carry",
      tops + [0 <= guard, guard <= B*B-bound(t), 0 <= tail, tail < bound(t)],
      guard + tail < B*B)
