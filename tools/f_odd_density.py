"""Independent odd and mixed F density references, python-flint 0.9."""

from flint import arb, ctx


def samples():
    for i, j in [(1, 1), (1, 2), (1, 129), (2, 1), (129, 1),
                 (3, 2), (4, 3), (3, 127), (62, 67), (65, 65)]:
        for arg in ["1e-120", "0.25", "1", "4", "1e120"]:
            yield i, j, arg
    for i, j in [(1, 1), (1, 128), (3, 1), (3, 127)]:
        yield i, j, "1e-1000000000000000400"
    for i in [1, 2, 129]:
        yield i, 1, "1e600000000000000000"


def generate():
    for i, j, arg in samples():
        a, b = arb(i) / 2, arb(j) / 2
        beta = a.gamma() * b.gamma() / (a + b).gamma()
        y = arb(arg) * a / b
        f = (a / b) * y**(a - 1) / ((1 + y)**(a + b) * beta)
        high_precision = i == j == 65 and arg == "1"
        e = int(f.log_base(10).floor().unique_fmpz()) - (275 if high_precision else 65)
        scaled = f / arb(10)**e
        lo = int(scaled.lower().floor().unique_fmpz())
        hi = int(scaled.upper().ceil().unique_fmpz())
        assert lo + 1 == hi
        print(i, j, arg, f"{lo}e{e}", f"{hi}e{e}")


if __name__ == "__main__":
    ctx.dps = 356
    generate()
