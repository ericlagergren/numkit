"""Independent 53-bit bounds for tiny arguments with python-flint 0.9.0."""

from flint import arb, ctx


def bounds(y):
    # Each neglected series correction is below 4x. Even after scaling
    # Y1 by 2^e the corresponding absolute error is below 2^-199997.
    y += arb(0, arb(2)**-1000)
    shift = int(y.log_base(2).floor().unique_fmpz()) - 52
    scaled = y / arb(2)**shift
    m = scaled.floor().unique_fmpz()
    if m is None or not m < scaled < m+1:
        raise ArithmeticError("unresolved truncation")
    if not abs(scaled - m - arb(1)/2) > 0:
        raise ArithmeticError("unresolved midpoint")
    return int(m), shift, int(scaled > m + arb(1)/2)


def row(values):
    return "{" + ", ".join(map(str, values)) + "}"


def generate():
    ctx.dps = 140
    mantissa = arb(3)/4
    ai = 1/(arb(3)**(arb(2)/3) * (arb(2)/3).gamma())
    for e in (-200000, 1-2**62):
        log = mantissa.log() + e*arb(2).log() + arb.const_euler()
        values = [-log, 2*(arb(2).log()-log)/arb.pi(), 2/(arb.pi()*mantissa), ai]
        m, shifts, increments = zip(*(bounds(v) for v in values))
        shifted = [shifts[0], shifts[1], shifts[2]-e, shifts[3]]
        print("        {" + f"{e}, {row(m)}, {row(shifted)}, {row(increments)}" + "},")


if __name__ == "__main__":
    generate()
