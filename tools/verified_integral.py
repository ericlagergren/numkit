"""Independent antiderivative bounds. Run with python-flint 0.9.0."""
from flint import arb, ctx

ctx.prec = 512
for name, y in [
    ("quarter_pi", arb.pi() / 4),
    ("peak", arb(16).atan() / 16),
    ("near_pole", arb(1001).log()),
]:
    # Require an unambiguous floor before emitting a whole decimal cell.
    left = (y * 10**100).floor().unique_fmpz()
    if left is None:
        raise ArithmeticError(name)
    print(name, f"{left}e-100", f"{left + 1}e-100")
