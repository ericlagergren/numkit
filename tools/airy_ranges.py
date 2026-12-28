"""Enclose every Airy extremum in each measurement using python-flint 0.9."""

from flint import arb, ctx


def windows():
    yield "-32", "-16"
    yield "-32", "0"
    yield "-9", "-0.5"
    yield "-4", "3"
    yield "-1e-70", "1e-70"
    yield "0", "32"
    yield "1", "8"
    for root in (arb.airy_ai_zero, arb.airy_bi_zero):
        for derivative, digits in [(1, 5), (0, 110)]:
            scaled = root(1, derivative) * 10**digits
            lower = int(scaled.floor().unique_fmpz())
            assert lower < scaled < lower + 1
            yield f"{lower}e-{digits}", f"{lower+1}e-{digits}"


def bounds(a, b, function, root):
    points = [a, b]
    for j in range(1, 100):
        turn = root(j, 1)
        if turn < a:
            break
        if turn < b:
            assert a < turn
            points.append(turn)
        else:
            assert turn > b
    else:
        raise ArithmeticError("incomplete enumeration")
    values = [function(x) * 10**190 for x in points]
    lo = min(int(y.lower().floor().unique_fmpz()) for y in values)
    hi = max(int(y.upper().ceil().unique_fmpz()) for y in values)
    return len(points) - 2, f"{lo}e-190", f"{hi}e-190"


if __name__ == "__main__":
    ctx.dps = 335
    for left, right in windows():
        a, b = arb(left), arb(right)
        ai = bounds(a, b, arb.airy_ai, arb.airy_ai_zero)
        bi = bounds(a, b, arb.airy_bi, arb.airy_bi_zero)
        print(left, right, *ai, *bi)
