"""Binary splitting and the enclosure for atan and atanh at z=a/b."""

import z3 as z

def prove(name, assumptions, conclusion):
    solver = z.SolverFor("QF_NRA")
    solver.set(timeout=10000)
    solver.add(*assumptions)
    if solver.check() != z.sat:
        raise RuntimeError(f"{name}: inconsistent or undecided hypotheses")
    solver.add(z.Not(conclusion))
    verdict = solver.check()
    if verdict != z.unsat:
        detail = solver.model() if verdict == z.sat else solver.reason_unknown()
        raise RuntimeError(f"{name}: {detail}")
    print("PASS", name)


def main():
    a, b, x, j = z.Reals("a b x j")
    num, den = z.Reals("num den")
    # Segment values start at power zero and with a positive sign.
    # The leaf denominator is j*b^2, where j=2*lo+1.
    prove("odd series leaf", [b > 0, j > 0, num == b**2, den == j*b**2],
          z.And(den > 0, j*num == den))

    # B_k=product of odd indices, Q_k=b^(2*length), P_k=a^(2*length).
    # Express T_l and T_r using the actual segment sums l and r. The
    # shift h=P_l/Q_l gives the next right-hand power relative to l.
    bl, br, ql, qr, l, r, h = z.Reals("bl br ql qr l r h")
    tl, tr, pl = l*bl*ql, r*br*qr, h*ql
    for sign in (1, -1):
        numerator = tl*br*qr + sign*pl*bl*tr
        denominator = (bl*br)*(ql*qr)
        prove(f"odd series merge sign {sign}", [],
              z.simplify(numerator - denominator*(l+sign*h*r), som=True) == 0)

    # Restoring the initial x=a/b multiplies the normalized sum by x.
    num = l*bl*ql
    prove("odd series restore first power", [b > 0, b*x == a],
          z.simplify(a*num-x*l*(b*bl*ql), som=True) == 0)

    # The j-th pair has terms t^i/j and -t^(i+1)/(j+2),
    # where t=x^2. Clear the two positive odd divisors.
    t, p = z.Reals("t p")
    prove("odd series alternating pair is nonnegative",
          [p >= 0, j > 0, t >= 0, 4*t <= 1],
          p*(j+2) - p*t*j >= 0)

    # On [0,x], the finite geometric derivative expansion has remainder
    # u^(2*m)/(1-u^2) for atanh and (-1)^m*u^(2*m)/(1+u^2) for atan.
    # U=u^(2*m) <= P=x^(2*m). Bound its magnitude by P/(1-x^2).
    u, small_power, large_power = z.Reals("u small_power large_power")
    for sign in (1, -1):
        prove(f"odd series derivative remainder sign {sign}",
              [0 <= u, u <= x, 2*x <= 1, 0 <= small_power,
               small_power <= large_power],
              z.And(1-sign*u**2 > 0,
                    (1-x**2)*small_power <= (1-sign*u**2)*large_power))
    # Integrate the bound over [0,x]. If x <= 2^-k and 2*k*m >= bits
    # then S*x^(2*m) <= 1 for S=2^bits by monotonicity of powers.
    # The integrated remainder is strictly below one fixed-point unit.
    scale, tail = z.Reals("scale tail")
    prove("odd series remainder below one unit",
          [0 <= x, 2*x <= 1, scale > 0, 0 <= large_power,
           scale*large_power <= 1, 0 <= tail,
           tail*(1-x**2) <= x*large_power],
          scale*tail < 1)

    floor, value, exact = z.Reals("floor value exact")
    prove("odd series fixed-point enclosure",
          [0 <= floor, floor <= value, value < floor+1,
           value-1 < exact, exact < value+1, 0 <= exact],
          z.And(z.If(floor >= 1, floor-1, 0) <= exact, exact < floor+2))


if __name__ == "__main__":
    main()
