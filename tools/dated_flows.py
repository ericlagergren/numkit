"""Generate day counts and dated cash flow references.

Year fractions use datetime and fractions. Present values and returns use
mpmath 1.3 at 400 digits. Run from the repository root.

python3 -B tools/dated_flows.py days > crates/numkit/tests/day_counts.txt
python3 -B tools/dated_flows.py flows > crates/numkit/tests/dated_flows.txt
"""

import random
import sys
from calendar import isleap, monthrange
from datetime import date
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 400


def last_february(d):
    return d.month == 2 and d.day == monthrange(d.year, 2)[1]


def actual_isda(a, b):
    """Count the days in each calendar year separately."""
    total = Fraction()
    for y in range(a.year, b.year + 1):
        first = max(a, date(y, 1, 1)).toordinal()
        last = min(b.toordinal(), date(y, 12, 31).toordinal() + 1)
        total += Fraction(last - first, 366 if isleap(y) else 365)
    return total


def thirty(a, b, first, second):
    """Ordinal difference in a calendar with twelve 30-day months."""
    def ordinal(d, day):
        return 30 * (12 * d.year + d.month) + day
    return Fraction(ordinal(b, second) - ordinal(a, first), 360)


def bond(a, b):
    first = 30 if a.day == 31 else a.day
    return thirty(a, b, first, 30 if b.day == 31 and a.day >= 30 else b.day)


def us(a, b):
    if not last_february(a):
        return bond(a, b)
    return thirty(a, b, 30, 30 if last_february(b) or b.day == 31 else b.day)


def european(a, b):
    return thirty(a, b, min(a.day, 30), min(b.day, 30))


def german(a, b, termination=None):
    def month_end(d):
        return d.day == monthrange(d.year, d.month)[1]
    first = 30 if month_end(a) and a.day != 30 else a.day
    keep = b.month == 2 and b == termination
    return thirty(a, b, first, 30 if month_end(b) and not keep else b.day)


RULES = {
    "act360": lambda a, b: Fraction((b - a).days, 360),
    "act365": lambda a, b: Fraction((b - a).days, 365),
    "actact": actual_isda,
    "bond": bond,
    "us": us,
    "european": european,
    "german": german,
    "maturity": lambda a, b: german(a, b, b),
}


def fraction(rule, a, b):
    if a > b:
        return -fraction(rule, b, a)
    return RULES[rule](a, b) if a != b else Fraction()


def days():
    edges = [date(*x) for x in [
        (1, 1, 1), (1900, 2, 28), (1900, 3, 1), (1999, 12, 31), (2000, 1, 1),
        (2000, 2, 29), (2023, 2, 28), (2023, 12, 31), (2024, 1, 1),
        (2024, 1, 30), (2024, 1, 31), (2024, 2, 28), (2024, 2, 29),
        (2024, 3, 1), (2024, 3, 30), (2024, 3, 31), (2024, 4, 30),
        (2025, 2, 28), (2100, 2, 28), (9999, 12, 30)]]
    pairs = [(a, b) for a in edges for b in edges]
    rng = random.Random(1583)
    span = date.max.toordinal() - 1
    for _ in range(120):
        a = date.fromordinal(rng.randint(1, span))
        reach = rng.choice([90, 800, 20000])
        b = a.toordinal() + rng.randint(-reach, reach)
        pairs.append((a, date.fromordinal(min(max(b, 1), span))))
    pairs.extend([(date.min, date.max), (date(9999, 12, 30), date.max)])
    print("# start end", *RULES)
    for a, b in pairs:
        print(a, b, *(fraction(r, a, b) for r in RULES))


def value(rule, rate, flows):
    q = 1 + mp.mpf(rate)
    start = flows[0][0]
    total = mp.mpf(0)
    for when, amount in flows:
        t = fraction(rule, start, when)
        total += mp.mpf(amount) / q ** (mp.mpf(t.numerator) / t.denominator)
    return total


def digits(x, n=80):
    """Truncate and append a nonzero digit for the irrational tail."""
    text = mp.nstr(abs(x), n + 40, strip_zeros=False, min_fixed=1, max_fixed=0)
    mantissa, _, exponent = text.partition("e")
    mantissa = mantissa.replace(".", "")
    tail = set(mantissa[n:n + 30])
    if tail in ({"0"}, {"9"}):
        raise ArithmeticError(f"unexpected rational value {text}")
    sign = "-" if x < 0 else ""
    return f"{sign}{mantissa[:n]}1e{int(exponent or 0) - n}"


def show(flows):
    return ",".join(f"{d}:{c}" for d, c in flows)


def flows():
    sheet = [(date(2008, 1, 1), "-10000"), (date(2008, 3, 1), "2750"),
             (date(2008, 10, 30), "4250"), (date(2009, 2, 15), "3250"),
             (date(2009, 4, 1), "2750")]
    shuffled = [sheet[0], sheet[3], sheet[1], sheet[4], sheet[2]]
    # Start at the last payment, so every other time is negative.
    backwards = sheet[::-1]
    # Two sign changes, with one return on either side of 15%.
    twice = [(date(2023, 1, 31), "-100"), (date(2024, 1, 31), "230"),
             (date(2025, 2, 10), "-132")]
    monthly = [(date(2023, 8, 31), "-1000.00")]
    for i in range(24):
        y, m = divmod(8 + i, 12)
        y, m = 2023 + y, m + 1
        monthly.append((date(y, m, monthrange(y, m)[1]), "46.13"))
    distant = [(date(1, 1, 1), "-1"), (date(4999, 7, 2), "3.5e30"),
               (date(9999, 12, 31), "7e88")]
    offset = [(date(2024, 2, 29), "-1e30"), (date(2024, 3, 1), "1e30")]
    named = {"sheet": sheet, "shuffled": shuffled, "backwards": backwards,
             "twice": twice, "monthly": monthly, "distant": distant,
             "offset": offset}
    print("# npv rule rate schedule value")
    for name, rule, rates in [
        ("sheet", "act365", ["0.09", "-0.5", "-0.999999", "1e-30", "12"]),
        ("sheet", "actact", ["0.09", "-0.01"]),
        ("sheet", "bond", ["0.21", "0.09"]),
        ("shuffled", "act365", ["0.09"]),
        ("backwards", "act360", ["0.09", "-0.9"]),
        ("twice", "act365", ["0.09", "0.15", "0.25"]),
        ("monthly", "us", ["0.0987654321"]),
        ("monthly", "german", ["0.0987654321"]),
        ("monthly", "european", ["0.1025"]),
        ("distant", "act365", ["0.021", "0.04"]),
        ("offset", "actact", ["0.05", "1e-40"]),
    ]:
        for rate in rates:
            x = value(rule, rate, named[name])
            print("npv", rule, rate, show(named[name]), digits(x))
    print("# irr rule lower upper schedule return")
    for name, rule, low, high in [
        ("sheet", "act365", "0", "1"),
        ("sheet", "actact", "-0.9", "5"),
        ("shuffled", "act365", "0", "1"),
        ("backwards", "act365", "0", "1"),
        ("monthly", "us", "0.01", "0.5"),
        ("monthly", "act360", "-0.5", "0.5"),
        ("twice", "act365", "0", "0.15"),
        ("twice", "act365", "0.15", "0.9"),
    ]:
        root = mp.findroot(lambda r: value(rule, r, named[name]),
                           (mp.mpf(low), mp.mpf(high)), solver="anderson",
                           tol=mp.mpf(10) ** -300)
        if not mp.mpf(low) < root < mp.mpf(high):
            raise ArithmeticError(f"no return for {name}")
        print("irr", rule, low, high, show(named[name]), digits(root))


if __name__ == "__main__":
    {"days": days, "flows": flows}[sys.argv[1]]()
