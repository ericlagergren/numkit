"""Integer quartic L-values from Acb and rational series, python-flint 0.9."""

from flint import acb, arb, ctx, dirichlet_char

from dirichlet_l_integer import exact


def component(x, s, weights):
    if s <= 0:
        value = exact(s, weights)
        assert (x * value.denominator).unique_fmpz() == value.numerator
        return [str(value)]
    scaled = x * arb(10)**165
    lo = int(scaled.lower().floor().unique_fmpz())
    hi = int(scaled.upper().ceil().unique_fmpz())
    assert hi == lo + 1 and lo < scaled < hi
    return [f"{lo}e-165", f"{hi}e-165"]


def generate():
    values = {(0, 0): "0", (1, 0): "+", (-1, 0): "-", (0, 1): "i", (0, -1): "j"}
    for q, index, orders in [
        (5, 2, [-32, -1, 0, 1, 2, 64]),
        (5, 3, [0, 1, 2]),
        (10, 3, [-2, 0, 1]),
        (13, 5, [-2, 1]),
        (15, 2, [-31, 0, 3]),
        (16, 5, [-1, 1]),
        (17, 4, [-3, 1]),
        (20, 3, [-3, 2]),
        (25, 7, [0, 2]),
        (26, 5, [0, 4]),
        (29, 12, [-32, 1]),
        (30, 7, [0, 64]),
        (32, 7, [-2, 1]),
    ]:
        chi = dirichlet_char(q, index)
        assert chi.order() == 4
        re = [int(chi(a).real.unique_fmpz()) for a in range(q)]
        im = [int(chi(a).imag.unique_fmpz()) for a in range(q)]
        encoded = "".join(values[z] for z in zip(re, im))
        for s in orders:
            y = acb(s).dirichlet_l(chi)
            print(encoded, s, *component(y.real, s, re), *component(y.imag, s, im))


if __name__ == "__main__":
    ctx.dps = 320
    generate()
