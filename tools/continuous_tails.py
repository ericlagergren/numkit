"""Generate exact rational checks for beta, F and Student t tails.

Only --scipy requires SciPy (checked with 1.17.0). Each row records
the law, two parameters (the second is unused for t), the variate,
its separately rounded lower and upper probabilities, and its density.
"""
import argparse
from decimal import Context, Decimal
from fractions import Fraction as Q
from math import comb, isclose

WIRE = Context(prec=140)
DEST = Context(prec=24)


def rounded(q, cx):
    return cx.divide(Decimal(q.numerator), Decimal(q.denominator))


def beta(z, a, b):
    """Integrate t^(a-1)(1-t)^(b-1) as a polynomial over Q."""
    integral = Q(0)
    for k in reversed(range(b)):
        integral = integral * z + Q((-1)**k * comb(b - 1, k), a + k)
    return z**a * a * comb(a + b - 1, a) * integral


def values(law, a, b, parameter):
    if law == 't':
        assert a % 2 == 0
        # r = sqrt(d+x²) - x. Then z = d/(d+r²) =
        # (1 + x/sqrt(d+x²))/2 has a symmetric beta distribution.
        x = (a / parameter - parameter) / 2
        z = a / (a + parameter**2)
        # dz/dx = d / (2 (d+x²)^(3/2)), with sqrt(d+x²) = x+r.
        jacobian = a / (2 * (x + parameter)**3)
        a = b = a // 2
    else:
        x = parameter
        if law == 'f':
            assert a % 2 == b % 2 == 0
            z = a * x / (a * x + b)
            jacobian = z * (1 - z) / x
            a, b = a // 2, b // 2
        else:
            assert law == 'beta'
            z = x
            jacobian = 1
    density = a * comb(a + b - 1, a) * z**(a - 1) * (1 - z)**(b - 1)
    return x, beta(z, a, b), beta(1 - z, b, a), density * jacobian


def row(law, a, b, parameter):
    t = Q(parameter)
    x, p, q, density = values(law, a, b, t)
    assert p + q == 1 and min(p, q) > 0
    assert Q(rounded(x, WIRE)) == x
    # Bracket both inverses independently of the Rust estimates.
    # The two perturbed parameters still give rational variates for t.
    eps = min(t, 1 - t) if law == 'beta' else t
    eps /= 10**40
    left, right = sorted(values(law, a, b, t + s * eps) for s in (-1, 1))
    assert rounded(left[0], DEST) == rounded(x, DEST) == rounded(right[0], DEST)
    for i, prob in enumerate((p, q), 1):
        recorded = rounded(prob, WIRE)
        assert rounded(prob, DEST) == DEST.plus(recorded)
        if recorded != 1:
            low, high = sorted((left[i], right[i]))
            assert low < Q(recorded) < high
    assert rounded(density, DEST) == DEST.plus(rounded(density, WIRE))
    return law, a, b, *(rounded(v, WIRE) for v in (x, p, q, density))


def rows():
    for a, b, x in [
        (1, 4, '.25'), (3, 7, '.125'), (16, 9, '.625'), (32, 33, '.5'),
        (61, 4, '.875'), (4, 62, '.125'), (6, 5, Q(1, 2**40)),
        (64, 1, '1e-10'), (11, 37, '1e-40'),
    ]:
        yield row('beta', a, b, x)
        yield row('beta', b, a, 1 - Q(x))
    for d, e, x in [
        (2, 6, '.125'), (4, 2, '.5'), (8, 14, '1.25'), (30, 20, '.375'),
        (64, 66, '2.5'), (64, 68, '1.875'), (10, 6, '1e-8'),
        (8, 32, '1e-100'), (8, 32, '1e100'),
    ]:
        yield row('f', d, e, x)
    for d, r in [
        (2, '1'), (4, '.5'), (8, '2'), (16, '2'), (30, '5'), (64, '5'),
        (66, '3'), (4, '1e-7'), (8, '1e-60'),
    ]:
        yield row('t', d, 0, r)
        yield row('t', d, 0, Q(d) / Q(r))


def scipy_check(data):
    from scipy import stats
    checks = 0
    for law, a, b, x, p, q, density in data:
        # Avoid underflow of the smaller tail in binary64.
        if float(min(p, q)) == 0:
            continue
        dist = {'beta': stats.beta, 'f': stats.f, 't': stats.t}[law]
        distribution = dist(a, b) if law != 't' else dist(a)
        probes = [
            (distribution.pdf, x, density),
            (distribution.cdf, x, p), (distribution.sf, x, q),
        ]
        # Binary64 loses the distance to 1 for the larger tail.
        if p <= Decimal('.999999'):
            probes.append((distribution.ppf, p, x))
        if q <= Decimal('.999999'):
            probes.append((distribution.isf, q, x))
        for function, argument, expected in probes:
            value = function(float(argument))
            if not isclose(value, float(expected), rel_tol=1e-11, abs_tol=0):
                raise ArithmeticError(law, a, b, function.__name__, argument, value, expected)
            checks += 1
    assert checks == 178
    print(f'{checks} SciPy binary64 comparisons passed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scipy', action='store_true')
    args = parser.parse_args()
    if args.scipy:
        scipy_check(rows())
    else:
        for record in rows():
            print(*record)
