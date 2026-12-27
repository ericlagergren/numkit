"""Regenerate closed_distributions.txt with mpmath 1.3.0.

python3 tools/closed_distributions.py > crates/numkit/tests/closed_distributions.txt
"""

from mpmath import mp


def cases():
    for args in [
        ("0.5", "1.5", "0.75"),
        ("23.125", "-0.25", "2.5"),
        ("1e-12", "0", "1"),
        ("1e12", "0", "1"),
        ("1", "0", "1"),
        ("2", "0.693147180559945309417232121458176568075500134360255254120680009493393621969694715605863326996418687", "1e-100"),
    ]:
        for op in ("pdf", "cdf", "sf"):
            yield "lognormal_" + op, *args
    for args in [
        ("0.25", "1.5", "0.75"),
        ("2.125", "0.75", "1.25"),
        ("1e-100", "1.5", "1"),
        ("20", "2.5", "2"),
        ("1." + "0"*99 + "1", "1e100", "1"),
    ]:
        for op in ("pdf", "cdf", "sf"):
            yield "weibull_" + op, *args
    # Force cancellation after the initial 64 guard digits.
    with mp.workdps(180):
        z = mp.sqrt(2) * mp.erfinv(mp.mpf("0.8"))
        mu = str(-int(z * 10**90))
        q = mp.nstr(mp.exp(-1), 90)
    yield "lognormal_inv", "0.9", mu, "1e90"
    yield "weibull_isf", q, "1e-90", "1"
    for p in ("0.3", "0.9999", "1e-120", "0." + "9"*90):
        for op in ("inv", "isf"):
            yield "lognormal_" + op, p, "1.25", "0.875"
            yield "weibull_" + op, p, "2.125", "7.75"


def reference(method, args, digits):
    with mp.workdps(digits):
        x, a, b = map(mp.mpf, args)
        if method.startswith("lognormal_"):
            if method.endswith(("inv", "isf")):
                z = mp.sqrt(2) * mp.erfinv(2*x - 1)
                y = mp.exp(a + b * (-z if method.endswith("isf") else z))
            else:
                z = (mp.log(x) - a) / b
                if method.endswith("pdf"):
                    y = mp.exp(-z*z/2) / (mp.sqrt(2*mp.pi)*b*x)
                else:
                    y = mp.erfc((z if method.endswith("sf") else -z) / mp.sqrt(2)) / 2
        elif method.endswith(("inv", "isf")):
            q = x if method.endswith("isf") else 1 - x
            y = b * (-mp.log(q))**(1/a)
        else:
            t = (x/b)**a
            if method.endswith("pdf"):
                y = a / b * (x/b)**(a - 1) * mp.exp(-t)
            elif method.endswith("cdf"):
                y = -mp.expm1(-t)
            else:
                y = mp.exp(-t)
        return mp.nstr(y, 86)


for name, *values in cases():
    expected = reference(name, values, 250)
    if expected != reference(name, values, 350):
        raise ArithmeticError(f"unstable reference for {name}{values}")
    print(name, *values, expected)
