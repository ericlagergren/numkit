"""Exercise both register and indirect returns from Python's native FFI."""

import ctypes as c
import sys


class Bid64(c.Structure):
    _fields_ = [("bits", c.c_uint64)]


class Bid128(c.Structure):
    _fields_ = [("lo", c.c_uint64), ("hi", c.c_uint64)]


class Result64(c.Structure):
    _fields_ = [("value", Bid64), ("flags", c.c_uint32)]


class Result128(c.Structure):
    _fields_ = [("value", Bid128), ("flags", c.c_uint32)]


class DecimalResult(c.Structure):
    _fields_ = [("value", c.c_void_p), ("flags", c.c_uint32)]


lib = c.CDLL(sys.argv[1])
lib.numkit_bid64_div.argtypes = [Bid64, Bid64, c.c_int32]
lib.numkit_bid64_div.restype = Result64
lib.numkit_bid128_add.argtypes = [Bid128, Bid128, c.c_int32]
lib.numkit_bid128_add.restype = Result128
lib.numkit_decimal_parse.argtypes = [c.c_char_p, c.c_size_t]
lib.numkit_decimal_parse.restype = DecimalResult
lib.numkit_decimal_clone.argtypes = [c.c_void_p]
lib.numkit_decimal_clone.restype = c.c_void_p
lib.numkit_decimal_format.argtypes = [c.c_void_p, c.POINTER(c.c_char), c.c_size_t]
lib.numkit_decimal_format.restype = c.c_size_t
lib.numkit_decimal_free.argtypes = [c.c_void_p]
lib.numkit_decimal_free.restype = None

one = Bid64(0x31C0000000000001)
zero = Bid64(0x31C0000000000000)
pole = lib.numkit_bid64_div(one, zero, 0)
assert pole.value.bits == 0x7800000000000000 and pole.flags == 4

wide = Bid128(1, 0x3040000000000000)
two = lib.numkit_bid128_add(wide, wide, 0)
assert (two.value.lo, two.value.hi, two.flags) == (2, wide.hi, 0)

# Free the source before using the clone. Exercise signed zero, a coefficient
# wider than 128 bits and the owned NaN returned on a syntax error.
large = b"1234567890" * 8 + b".500"
for text, expected, flags in [
    (b"-0.00", b"-0.00", 0),
    (large, large, 0),
    (b"?", b"NaN", 0x42),
]:
    parsed = lib.numkit_decimal_parse(text, len(text))
    try:
        assert parsed.value and parsed.flags == flags
        clone = lib.numkit_decimal_clone(parsed.value)
        assert clone and clone != parsed.value
    finally:
        lib.numkit_decimal_free(parsed.value)

    try:
        n = lib.numkit_decimal_format(clone, None, 0)
        assert n == len(expected)
        buf = c.create_string_buffer(n + 1)
        buf.raw = b"!" * (n + 1)

        # A buffer one byte short must hold an empty string.
        needed = lib.numkit_decimal_format(clone, buf, n)
        assert needed == n and buf.value == b"" and buf[n] == b"!"

        written = lib.numkit_decimal_format(clone, buf, n + 1)
        assert written == n and buf.raw == expected + b"\0"
    finally:
        lib.numkit_decimal_free(clone)
