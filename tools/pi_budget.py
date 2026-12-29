"""Round directed MPFR bounds for pi at the first precision over the default budget."""
import ctypes as c

from transcendental import DOWN, UP, Real, lib


def rounded(direction, digits):
    x = Real()
    lib.mpfr_init2(c.byref(x), 4 * digits)
    try:
        lib.mpfr_const_pi(c.byref(x), direction)
        buf = c.create_string_buffer(digits + 2)
        exponent = c.c_long()
        # MPFR_RNDN rounds the endpoint to the requested number of decimal digits.
        lib.mpfr_get_str(buf, c.byref(exponent), 10, digits, c.byref(x), 0)
        if exponent.value != 1 or len(buf.value) != digits:
            raise ArithmeticError("unexpected pi encoding")
        return buf.value[:1].decode() + "." + buf.value[1:].decode()
    finally:
        lib.mpfr_clear(c.byref(x))


if __name__ == "__main__":
    lo, hi = (rounded(direction, 99_969) for direction in (DOWN, UP))
    if lo != hi:
        raise ArithmeticError("MPFR bounds disagree")
    print(lo)
