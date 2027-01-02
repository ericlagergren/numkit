"""Widths, cut coordinates and counters for exact rectangle isolation."""

import z3 as z

from odd_rational import prove


d, i, j = z.Reals("d i j")
num = 2*d+i
den = 4*d
prove("rectangle candidate fraction fits widened types",
      [1 <= d, d <= 2**64-1, 0 <= i, i <= d],
      z.And(0 < num, num < 2**127, 0 < den, den < 2**128,
            2*num >= den, 4*num <= 3*den))

first, later = z.Reals("first later")
prove("rectangle candidate fractions are distinct",
      [1 <= d, 0 <= i, i < j, j <= d,
       first*den == 2*d+i, later*den == 2*d+j],
      first < later)

lo, hi, cut, t = z.Reals("lo hi cut t")
prove("rectangle children have positive shrinking sides",
      [lo < hi, 2*t >= 1, 4*t <= 3, cut == lo + (hi-lo)*t],
      z.And(lo < cut, cut < hi,
            4*(cut-lo) <= 3*(hi-lo), 4*(hi-cut) <= 3*(hi-lo),
            4*(cut-lo) >= hi-lo, 4*(hi-cut) >= hi-lo))

attempts, limit = z.Ints("attempts limit")
prove("rectangle split budget increment fits u32",
      [0 <= attempts, attempts <= limit, limit < 2**32, attempts != limit],
      z.And(attempts + 1 <= limit, attempts + 1 < 2**32))

# On a certified root-free cut each root belongs to one child. Given
# additive counts, subtracting the counted child yields the sibling count.
parent, left, right = z.Reals("parent left right")
prove("rectangle sibling counts are preserved by subtraction",
      [0 <= left, 0 <= right, parent == left + right, parent < 2**64],
      z.And(0 <= parent-left, parent-left < 2**64, parent-left == right))
