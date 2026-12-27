"""mpmath 1.3.0 references for the two real branches.

python3 tools/lambert_w.py > crates/numkit/tests/lambert_w.txt
"""

import mpmath as mp


def evaluate(x, branch, precision):
    with mp.workdps(precision):
        value = mp.lambertw(mp.mpf(x), branch)
        if not mp.isfinite(value) or mp.im(value):
            raise ValueError(x)
        return mp.nstr(value, 86)


with mp.workdps(240):
    near = f"-{int(mp.exp(-1)*10**100)}e-100"
for x in [
    near, "-0.36787944117144232159", "-0.367", "-0.3", "-0.25", "-0.24999",
    "-0.1", "-1e-23", "-1e-50000", "-1e-999999999999999999",
    "1e-25", "0.0825", "1", "3.999", "4", "4.0001", "5", "100", "1e90",
    "1e50000", "1e999999999999999999",
]:
    for branch in ([0, -1] if x.startswith("-") else [0]):
        if branch == 0 and x in ("-1e-50000", "-1e-999999999999999999"):
            # The difference from x would disappear at the fixture precision.
            continue
        value = evaluate(x, branch, 240)
        if value != evaluate(x, branch, 340):
            raise ArithmeticError("insufficient precision")
        print(branch, x, value)
