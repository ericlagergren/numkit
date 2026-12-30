"""Check the real-algebra steps of standalone-gamma-inc.inc with Z3.

Run with z3-solver==4.15.4.0. See README.md for the integral identities,
Taylor bounds and the correspondence with outward integer arithmetic.
"""

from z3 import And, Not, Reals, SolverFor, sat, unsat


def prove(label, assumptions, conclusion):
    solver = SolverFor("QF_NRA")
    solver.add(*assumptions)
    if solver.check() != sat:
        raise RuntimeError(f"{label}: inconsistent or unresolved hypotheses")
    solver.add(Not(conclusion))
    if solver.check() != unsat:
        raise RuntimeError(f"{label}: unproved")
    print(f"proved {label}")


# Denominator step, with u = y + d_next and b = j + 1.
c, C, u, U, b = Reals("c C u U b")
prove("fraction step and range", [0 <= c, c <= C, 0 < u, u <= U, b > 0],
      And(0 <= c*u/(u+b), c*u/(u+b) <= C*U/(U+b), C*U/(U+b) <= C))

lo, hi, t, T, x = Reals("lo hi t T x")
prove("positive ratio", [0 < lo, lo <= hi, 0 < t, t <= T], lo/T <= hi/t)
prove("square root and reciprocal", [0 < lo, lo*lo <= x, x < (lo+1)**2,
                                      hi >= 0, hi*hi == x],
      And(lo <= hi, hi < lo+1, 1/(lo+1) < 1/hi, 1/hi <= 1/lo))

# Signed Taylor moments. The sign of the denominator is independent
# of the parity of the Taylor term.
for odd in (False, True):
    for positive in (False, True):
        sign = -1 if odd else 1
        left, right = (hi, lo) if positive ^ odd else (lo, hi)
        prove(f"moment odd={odd} positive={positive}",
              [lo <= hi, c > 0 if positive else c < 0],
              sign*(1-left)/c <= sign*(1-right)/c)

prove("upward recurrence", [lo <= hi, t <= T, c > 0, x > 0],
      And(c*lo+t <= c*hi+T, x*t <= x*T))
prove("downward recurrence", [lo <= hi, t <= T, c < 0, x > 0],
      (hi-t/x)/c <= (lo-T/x)/c)

# For r <= -1/2, G = Gamma(r,x), E = x^r exp(-x), and H = Gamma(r+1,x).
# G >= E/(x+1-r) follows from d_0 <= 1-r.
r, G, E, H = Reals("r G E H")
prove("downward difference retains at least one fifth",
      [2*r <= -1, x > 0, x <= 1, E > 0, G*(x+1-r) >= E, H == r*G+E],
      5*(E-H) >= E)
