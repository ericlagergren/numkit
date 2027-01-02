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

# For the wide kernel the top block begins at 2l. The remaining pairs
# with i < l (and symmetrically j < l) either belong to the shifted
# child at k or are the single correction at the cut c=n-2.
n, k, i, j = z.Ints("n k i j")
l = n-k
c = n-2
split = [n > 96, z.Or(k == (60*n)/100, k == (67*n)/100)]
prove("wide split separates the low block",
      split, z.And(2*l <= c, l >= 2, k < n, k + (l-2) == c))
prove("wide wing covers the cutoff and higher columns",
      split + [0 <= i, i < l, 0 <= j, j < n],
      (i+j >= c) == z.Or(z.And(j >= k, i+(j-k) >= l-2),
                         z.And(i == l-1, j == k-1)))
# Starting with E_0=0, E_c bounds the missing raw sum in units of
# B^c. Extending the omitted region by one degree adds c+1 terms.
error = z.Real("error")
prove("wide omitted triangle induction", [c >= 0, 0 <= error, error <= c*B],
      error + (c+1)*(B-1)**2 < (c+1)*B*B)
limit = z.Int("limit")
prove("wide guard and error fit u128 and preserve quotient",
      [1 <= c, c <= 767, 1 <= limit, limit <= B, 0 <= guard,
       guard < limit*B, guard+c*B <= limit*B, 0 <= error, error < c*B],
      z.And(guard+error < limit*B, guard+c*B < 2**128))

# Inputs just below multiples of the largest possible cutoff leave
# the same remainder xy at every smaller cutoff of at least B^2.
# Omitting just the units pair moves the lower bound below that multiple.
x, y, unit = z.Reals("deficit_x deficit_y cut_unit")
prove("wide low pair forces a straddle",
      [0 < x, 0 < y, x+y < B, B*B <= unit],
      z.And(0 < x*y, x*y < unit, x*y < (B-x)*(B-y)))
