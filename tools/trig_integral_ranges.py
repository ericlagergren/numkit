"""Range bounds for Si and Ci via all turns and python-flint 0.9."""

from flint import arb, ctx


WINDOWS = [
    ("-128", "128"),
    ("-6", "0.1"),
    ("-0.5", "3.25"),
    ("0", "1e-50"),
    ("0", "1.5707963267948966"),
    ("0", "128"),
    ("0.1", "1"),
    ("1", "128"),
    ("1.5707963267948967", "8"),
    ("2", "3.1415926535897932"),
    ("3.1415926535897933", "16"),
    ("20", "30"),
    ("120", "128"),
    ("127.2", "128"),
]


def image(lo, hi, cosine):
    a, b = arb(lo), arb(hi)
    assert a < b and b > 0
    partial = cosine and a <= 0
    points = [b] if partial else [a, b]
    # Enumerate every turn. Check each comparison is unambiguous.
    multiples = range(1, 82, 2) if cosine else range(-80, 81, 2)
    for k in multiples:
        if k == 0:
            continue
        turn = arb.pi() * k / 2
        if a < turn < b:
            points.append(turn)
        else:
            assert turn < a or turn > b
    values = [(x.ci() if cosine else x.si()) * 10**96 for x in points]
    lb = min(int(y.lower().floor().unique_fmpz()) for y in values)
    ub = max(int(y.upper().ceil().unique_fmpz()) for y in values)
    return "-inf" if partial else f"{lb}e-96", f"{ub}e-96"


if __name__ == "__main__":
    ctx.dps = 300
    for left, right in WINDOWS:
        print(left, right, *image(left, right, False), *image(left, right, True))
