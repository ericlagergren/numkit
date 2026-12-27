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
lib.numkit_decimal_free.argtypes = [c.c_void_p]
lib.numkit_decimal_free.restype = None

one = Bid64(0x31C0000000000001)
zero = Bid64(0x31C0000000000000)
pole = lib.numkit_bid64_div(one, zero, 0)
assert pole.value.bits == 0x7800000000000000 and pole.flags == 4

wide = Bid128(1, 0x3040000000000000)
two = lib.numkit_bid128_add(wide, wide, 0)
assert (two.value.lo, two.value.hi, two.flags) == (2, wide.hi, 0)

# Even a syntax error returns an owned handle.
bad = lib.numkit_decimal_parse(b"?", 1)
try:
    assert bad.value and bad.flags == 0x42
finally:
    lib.numkit_decimal_free(bad.value)
