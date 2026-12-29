"""Independent interior samples from python-flint 0.9 theta ratios."""

from flint import acb, ctx

from jacobi_elliptic import values


def boxes():
    yield "0.125", "0.75", "0.625", "0.9"
    yield "-8", "-7.99", "0.03", "0.1"
    yield "-5", "-1.25", "0.25", "0.5"
    yield "-4", "4", "0.375", "0.625"
    yield "8", "8", "0", "1"
    yield "1.8", "1.9125", "0.5", "0.5"
    yield "5.25", "6.5", "0.2", "1"
    near = "0." + "9" * 100
    yield "8", "8", near, near
    yield "7.95", "8", near, "1"
    yield "9", "9.25", near, "1"
    yield "-18.55", "-18.5", "0.5", "0.5"
    yield "16.68", "16.69", "0.5", "0.5"
    yield "20", "20.125", "0.5", "1"
    yield "-100", "200", "0", "0"
    yield "1854074677301371918433850347197.1", "1854074677301371918433850347197.12", "0.5", "0.5"


def axis(a, b):
    a, b = acb(a), acb(b)
    if a == b:
        return [a]
    return [a] + [(a * (4 - j) + b * j) / 4 for j in range(1, 4)] + [b]


def samples(a, b, c, d):
    outputs = []
    for u in axis(a, b):
        for m in axis(c, d):
            v = values(u, m) if u != 0 else (acb(0), acb(1), acb(1))
            assert all(z.imag.contains(0) for z in v)
            outputs.append(v)
    for column in zip(*outputs):
        scaled = [x.real * 10**145 for x in column]
        lo = min(int(x.lower().floor().unique_fmpz()) for x in scaled)
        hi = max(int(x.upper().ceil().unique_fmpz()) for x in scaled)
        yield f"{lo}e-145"
        yield f"{hi}e-145"


if __name__ == "__main__":
    ctx.dps = 440
    for args in boxes():
        print(*args, *samples(*args))
