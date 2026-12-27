"""Generate interval_powers.txt using python-flint.

Run python3 tools/interval_powers.py > crates/numkit/tests/interval_powers.txt
"""
from flint import arb, ctx

ctx.dps = 160
scale = 10**100
for base, power in [
    ("3", "0.5"), ("0.25", "-1.2"), ("2.125", "3.25"), ("1.01", "-99.5"),
    ("0.001", "0.125"), ("1.125", "-3.125"), ("5.75", "1.125"),
    ("0.9375", "4.125"), ("15", "-1.75"), ("3.75", "0.75"),
]:
    result = arb(base)**arb(power)
    lo = (result * scale).floor().unique_fmpz()
    if lo is None:
        raise ArithmeticError("increase the precision")
    print(base, power, f"{lo}e-100", f"{lo + 1}e-100")
