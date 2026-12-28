"""Reference probabilities for integer Student t laws via incomplete beta."""

from mpmath import mp


def cases():
    for df in range(1, 64, 2):
        yield df, "0.5"
        yield df, "12"
    yield 1, "0.50000000000001"
    yield 3, "1e10"
    yield 7, "1.2"
    yield 9, "3"
    yield 9, "3.00000000000000000000000000000000001"
    yield 63, "7.937253933193771"
    yield 63, "7.937253933193772"
    yield 63, "1e120"


def row(df, xs, digits):
    with mp.workdps(digits):
        x = mp.mpf(xs)
        a, b = mp.mpf(df) / 2, mp.mpf("0.5")
        z = df / (df + x * x)
        sf = mp.betainc(a, b, 0, z, regularized=True) / 2
        return mp.nstr(1 - sf, 100), mp.nstr(sf, 100)


if __name__ == "__main__":
    for df, xs in cases():
        refs = row(df, xs, 160)
        assert refs == row(df, xs, 240)
        print(df, xs, *refs)
