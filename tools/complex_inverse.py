"""Principal values away from cuts, independently evaluated with mpmath."""

from mpmath import mp


def generate():
    mp.dps = 200
    for x, y in [
        ("0.75", "-1.125"), ("-1.125", "-0.75"), ("1", "1e-60"),
        ("-1e-60", "-1"), ("2", "1e-34"), ("-0.5", "-1e-20"),
        ("1e-30", "1e-31"), ("-1e-25", "0.875"), ("5e40", "4e40"),
        ("3.25", "6.5"), ("-1.5", "3"), ("1e-12", "-7.5"),
    ]:
        z = mp.mpc(x, y)
        row = [x, y]
        for f in (mp.asin, mp.acos, mp.atan, mp.asinh, mp.acosh, mp.atanh):
            w = f(z)
            row.extend(mp.nstr(t, 100) for t in (w.real, w.imag))
        yield row


if __name__ == "__main__":
    for values in generate():
        print(*values)
