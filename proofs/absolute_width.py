"""Interval obligations for absolute width and cooperative point refinement."""

import z3 as z

from odd_rational import prove


point, lo, hi, width, tolerance = z.Reals("point lo hi width tolerance")
prove(
    "absolute width certified by outward subtraction",
    [lo <= point, point <= hi, hi - lo <= width, width <= tolerance],
    z.And(0 <= hi - lo, hi - lo <= tolerance),
)
prove(
    "absolute width zero forces singleton",
    [lo <= point, point <= hi, hi - lo <= width, width <= 0],
    z.And(lo == point, hi == point),
)

grid_lo, grid_hi, grid_width = z.Reals("grid_lo grid_hi grid_width")
prove(
    "absolute width accepted outward grid",
    [
        grid_lo <= lo,
        lo <= point,
        point <= hi,
        hi <= grid_hi,
        grid_hi - grid_lo <= grid_width,
        grid_width <= tolerance,
    ],
    z.And(grid_lo <= point, point <= grid_hi, grid_hi - grid_lo <= tolerance),
)

# The visible enclosure changes only when a pass publishes a new enclosure.
# The merge uses the greater lower endpoint and the lesser upper endpoint.
current_lo, current_hi = z.Reals("current_lo current_hi")
publish = z.Bool("publish")
merged_lo = z.If(lo >= current_lo, lo, current_lo)
merged_hi = z.If(hi <= current_hi, hi, current_hi)
next_lo = z.If(publish, merged_lo, lo)
next_hi = z.If(publish, merged_hi, hi)
prove(
    "absolute width suspended pass preserves visible bounds",
    [lo <= point, point <= hi, z.Not(publish)],
    z.And(next_lo == lo, next_hi == hi),
)
prove(
    "absolute width publication preserves containment and narrows bounds",
    [
        lo <= point,
        point <= hi,
        z.Implies(publish, z.And(current_lo <= point, point <= current_hi)),
    ],
    z.And(lo <= next_lo, next_lo <= point, point <= next_hi, next_hi <= hi),
)
prove(
    "absolute width certification survives resumption",
    [
        lo <= point,
        point <= hi,
        hi - lo <= tolerance,
        z.Implies(publish, z.And(current_lo <= point, point <= current_hi)),
    ],
    next_hi - next_lo <= tolerance,
)
