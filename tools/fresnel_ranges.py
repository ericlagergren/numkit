"""All extrema for normalized Fresnel integrals using python-flint 0.9."""

from fractions import Fraction

from flint import arb, ctx


WINDOWS = [
    ("0", "2"),
    ("1", "4"),
    ("-2", "-1"),
    ("-1.125", "0.875"),
    ("-16", "16"),
    ("15.75", "16"),
    ("-15.625", "-15.5"),
    ("3.125", "6.75"),
    ("0.3", "0.7"),
    ("1.7320508075688773", "3"),
    ("2.4494897427831781", "3"),
    ("3", "3.3166247903553998"),
    ("3", "3.4641016151377545"),
]


def turns(a, b, sine):
    # Compare using exact rational squares before taking any square roots.
    for left, right, sign in [(a, b, 1), (-b, -a, -1)]:
        if right <= 0:
            continue
        for k in range(2 if sine else 1, 257, 2):
            if max(0, left) ** 2 <= k <= right**2:
                yield sign * arb(k).sqrt()


def image(a, b, sine):
    evaluate = arb.fresnel_s if sine else arb.fresnel_c
    candidates = [arb(a), arb(b), *turns(Fraction(a), Fraction(b), sine)]
    values = [evaluate(x, normalized=True) * 10**72 for x in candidates]
    low = min(int(y.lower().floor().unique_fmpz()) for y in values)
    high = max(int(y.upper().ceil().unique_fmpz()) for y in values)
    return f"{low}e-72", f"{high}e-72"


if __name__ == "__main__":
    ctx.dps = 320
    for lo, hi in WINDOWS:
        print(lo, hi, *image(lo, hi, False), *image(lo, hi, True))
