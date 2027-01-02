"""Type headroom, refinement, and the terminating central erf recurrence."""

import z3 as z

from odd_rational import prove


maximum, capacity, p, w, digits = z.Ints("maximum capacity p w digits")
guard = z.Int("guard")
start = z.If(p + guard < capacity, p + guard, capacity)
nxt = z.If(2 * w < capacity, 2 * w, capacity)

prove("Gaussian initial working width fits the context",
      [1 <= p, 1 <= capacity, 0 <= guard],
      z.And(1 <= start, start <= capacity))
prove("Gaussian doubling advances to capacity",
      [1 <= w, w < capacity],
      z.And(w < nxt, nxt <= capacity,
            z.If(2 * w >= capacity, nxt == capacity, nxt == 2 * w)))
prove("Gaussian inverse seed capacity is exactly the forward grid capacity",
      [1 <= digits, 98 <= capacity],
      (digits <= capacity / 2 - 48) == (2 * (digits + 48) <= capacity))
prove("Gaussian grid offsets and coefficient width fit the target word",
      [maximum >= 2**32 - 1, 1 <= w, 16 * w <= maximum],
      z.And(2 * w <= maximum, 4 * w <= maximum, 3 * w + 64 <= maximum))

upper, rounded = z.Ints("upper rounded")
exact = z.Real("exact")
# When an upper enclosure of the term is bigger than one grid unit and
# the next ratio is at most 1/2, a ceiling still strictly decreases it.
# Later ratios decrease, so the one-unit stopping condition is reached.
prove("Gaussian half-ratio recurrence decreases the upper integer term",
      [upper >= 2, 0 <= exact, 2 * exact <= upper, rounded < exact + 1],
      rounded < upper)

first, suffix, tail = z.Reals("first suffix tail")
prove("Gaussian central stop encloses the remaining geometric tail",
      [0 <= first, first <= upper, 0 <= suffix, suffix <= first,
       tail == first + suffix],
      z.And(0 <= tail, tail <= 2 * upper))
