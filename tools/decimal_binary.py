"""Generate decimal_binary.txt using libmpfr6. Run from the repository root.

python3 tools/decimal_binary.py > crates/numkit/tests/decimal_binary.txt
"""
import ctypes as c
import struct

from transcendental import Real, lib, set_decimal, DOWN, UP


def rounded(x, mode, width):
    """Read the result directly at the target precision, including subnormals."""
    read = lib.mpfr_get_flt if width == 32 else lib.mpfr_get_d
    read.restype = c.c_float if width == 32 else c.c_double
    result = read(c.byref(x), mode)
    cmp = lib.mpfr_cmp_d(c.byref(x), c.c_double(result))
    relation = "<" if cmp > 0 else ">" if cmp < 0 else "="
    return relation + struct.pack(">f" if width == 32 else ">d", result).hex()


def cases():
    yield from ("0", "-0", "0.1", "0.125", "16777217", "9007199254740993",
                "1.00000017881393432617187499", "1e-400", "1e400", "1e-324",
                "3e-324", "1.17549435e-38", "2.2250738585072014e-308",
                "340282346638528859811704183484516925440", "1.7976931348623157e308")
    for p, top, bottom in ((24, 128, 150), (53, 1024, 1075)):
        # Halfway at one, at overflow and at zero.
        yield f"{10**p + 5**p}e-{p}"
        yield str(2**top - 2**(top - p - 1))
        yield f"{5**bottom}e-{bottom}"


def main():
    lo, hi = Real(), Real()
    for v in (lo, hi):
        lib.mpfr_init2(c.byref(v), 8192)
    try:
        for magnitude in cases():
            for sign in ("", "-") if magnitude not in ("0", "-0") else ("",):
                x = sign + magnitude
                set_decimal(lo, x, DOWN)
                set_decimal(hi, x, UP)
                values = []
                # MPFR nearest-even, toward zero, up, down, away from zero.
                for mode in range(5):
                    for width in (32, 64):
                        a = rounded(lo, mode, width)
                        if a != rounded(hi, mode, width):
                            raise ArithmeticError(f"ambiguous {x} in mode {mode}")
                        values.append(a)
                print(x, *values)
    finally:
        for v in (lo, hi):
            lib.mpfr_clear(c.byref(v))


if __name__ == "__main__":
    main()
