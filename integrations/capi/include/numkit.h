// C interface to numkit. cbindgen 0.29.4 generates this file from src/.
// Edit the Rust source and run the command in README.md instead.
//
// Every function is reentrant and keeps no state between calls. Functions
// that take `flags` add NUMKIT_STATUS_* bits to `*flags` and never clear any.
// Test them against a mask of your own to trap a condition. `mode` is a
// numkit_rounding value. Any other number gives a quiet NaN with
// NUMKIT_STATUS_INVALID_CONTEXT.
//
// A "Safety" section lists what the caller must guarantee.

#ifndef NUMKIT_H
#define NUMKIT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

// An exponent was constrained to fit the format.
#define NUMKIT_STATUS_CLAMPED 1

// Text was malformed. Also raises `NUMKIT_STATUS_INVALID_OPERATION`.
#define NUMKIT_STATUS_CONVERSION_SYNTAX 2

// A nonzero finite value was divided by zero, or the exact result is
// infinite.
#define NUMKIT_STATUS_DIVISION_BY_ZERO 4

// An integer quotient does not fit. Also raises
// `NUMKIT_STATUS_INVALID_OPERATION`.
#define NUMKIT_STATUS_DIVISION_IMPOSSIBLE 8

// Zero was divided by zero. Also raises `NUMKIT_STATUS_INVALID_OPERATION`.
#define NUMKIT_STATUS_DIVISION_UNDEFINED 16

// The result differs from the mathematical value.
#define NUMKIT_STATUS_INEXACT 32

// An operand is outside the domain of the operation.
#define NUMKIT_STATUS_INVALID_OPERATION 64

// The rounded magnitude exceeds the finite range.
#define NUMKIT_STATUS_OVERFLOW 128

// Digits were discarded, possibly only zeros.
#define NUMKIT_STATUS_ROUNDED 256

// The result was below the normal range before rounding.
#define NUMKIT_STATUS_SUBNORMAL 512

// The result is subnormal and inexact.
#define NUMKIT_STATUS_UNDERFLOW 1024

// The working precision could not decide the rounding. The result is a NaN.
#define NUMKIT_STATUS_INSUFFICIENT_STORAGE 2048

// The rounding mode is not one of the `numkit_rounding` values. Also raises
// `NUMKIT_STATUS_INVALID_OPERATION`.
#define NUMKIT_STATUS_INVALID_CONTEXT 4096

// Reserved for simplified arithmetic. No function here raises it.
#define NUMKIT_STATUS_LOST_DIGITS 8192

// A defect in numkit was contained and the result is a NaN. Please
// report it.
#define NUMKIT_STATUS_INTERNAL 2147483648

// Bytes that hold any formatted decimal32, including the terminator.
#define NUMKIT_BID32_TEXT_SIZE 16

// Bytes that hold any formatted decimal64, including the terminator.
#define NUMKIT_BID64_TEXT_SIZE 25

// Bytes that hold any formatted decimal128, including the terminator.
#define NUMKIT_BID128_TEXT_SIZE 43

// Result of a comparison.
enum numkit_order
#if defined(__cplusplus) || __STDC_VERSION__ >= 202311L
  : int32_t
#endif // defined(__cplusplus) || __STDC_VERSION__ >= 202311L
 {
  // The first operand is less.
  NUMKIT_ORDER_LESS = -1,
  // The operands are equal.
  NUMKIT_ORDER_EQUAL = 0,
  // The first operand is greater.
  NUMKIT_ORDER_GREATER = 1,
  // At least one operand is a NaN.
  NUMKIT_ORDER_UNORDERED = 2,
};
#ifndef __cplusplus
#if __STDC_VERSION__ >= 202311L
typedef enum numkit_order numkit_order;
#else
typedef int32_t numkit_order;
#endif // __STDC_VERSION__ >= 202311L
#endif // __cplusplus

// Class of a floating-point value, in the order of IEEE 754 `class`.
enum numkit_class
#if defined(__cplusplus) || __STDC_VERSION__ >= 202311L
  : int32_t
#endif // defined(__cplusplus) || __STDC_VERSION__ >= 202311L
 {
  // Signaling NaN of either sign.
  NUMKIT_CLASS_SIGNALING_NAN = 0,
  // Quiet NaN of either sign.
  NUMKIT_CLASS_QUIET_NAN = 1,
  // Negative infinity.
  NUMKIT_CLASS_NEGATIVE_INFINITY = 2,
  // Negative normal number.
  NUMKIT_CLASS_NEGATIVE_NORMAL = 3,
  // Negative subnormal number.
  NUMKIT_CLASS_NEGATIVE_SUBNORMAL = 4,
  // Negative zero.
  NUMKIT_CLASS_NEGATIVE_ZERO = 5,
  // Positive zero.
  NUMKIT_CLASS_POSITIVE_ZERO = 6,
  // Positive subnormal number.
  NUMKIT_CLASS_POSITIVE_SUBNORMAL = 7,
  // Positive normal number.
  NUMKIT_CLASS_POSITIVE_NORMAL = 8,
  // Positive infinity.
  NUMKIT_CLASS_POSITIVE_INFINITY = 9,
};
#ifndef __cplusplus
#if __STDC_VERSION__ >= 202311L
typedef enum numkit_class numkit_class;
#else
typedef int32_t numkit_class;
#endif // __STDC_VERSION__ >= 202311L
#endif // __cplusplus

// Rounding modes. Functions take a mode as `int32_t` and check it.
enum numkit_rounding
#if defined(__cplusplus) || __STDC_VERSION__ >= 202311L
  : int32_t
#endif // defined(__cplusplus) || __STDC_VERSION__ >= 202311L
 {
  // To nearest, ties to an even digit. IEEE 754 `roundTiesToEven`.
  NUMKIT_ROUNDING_HALF_EVEN = 0,
  // To nearest, ties away from zero. IEEE 754 `roundTiesToAway`.
  NUMKIT_ROUNDING_HALF_UP = 1,
  // To nearest, ties toward zero.
  NUMKIT_ROUNDING_HALF_DOWN = 2,
  // To nearest, ties toward positive infinity.
  NUMKIT_ROUNDING_HALF_CEILING = 3,
  // To nearest, ties toward negative infinity.
  NUMKIT_ROUNDING_HALF_FLOOR = 4,
  // Toward zero. IEEE 754 `roundTowardZero`.
  NUMKIT_ROUNDING_DOWN = 5,
  // Away from zero.
  NUMKIT_ROUNDING_UP = 6,
  // Toward positive infinity. IEEE 754 `roundTowardPositive`.
  NUMKIT_ROUNDING_CEILING = 7,
  // Toward negative infinity. IEEE 754 `roundTowardNegative`.
  NUMKIT_ROUNDING_FLOOR = 8,
  // Away from zero if truncation leaves 0 or 5 as the last digit,
  // otherwise toward zero.
  NUMKIT_ROUNDING_ZERO_FIVE_UP = 9,
};
#ifndef __cplusplus
#if __STDC_VERSION__ >= 202311L
typedef enum numkit_rounding numkit_rounding;
#else
typedef int32_t numkit_rounding;
#endif // __STDC_VERSION__ >= 202311L
#endif // __cplusplus

// An IEEE 754 decimal32 value in the binary integer (BID) encoding.
//
// Size 4, alignment of `uint32_t`. Every bit pattern is valid.
typedef struct {
  // The interchange word in native byte order.
  uint32_t bits;
} numkit_bid32;

// An IEEE 754 decimal64 value in the binary integer (BID) encoding.
//
// Size 8, alignment of `uint64_t`. Every bit pattern is valid.
typedef struct {
  // The interchange word in native byte order.
  uint64_t bits;
} numkit_bid64;

// An IEEE 754 decimal128 value in the binary integer (BID) encoding.
//
// Size 16, alignment of `uint64_t`. Every bit pattern is valid. The low
// half comes first on every platform, and each half has native byte order.
typedef struct {
  // Bits 0 through 63 of the interchange word.
  uint64_t lo;
  // Bits 64 through 127, with the sign on top.
  uint64_t hi;
} numkit_bid128;

#ifdef __cplusplus
extern "C" {
#endif // __cplusplus

// Compute `x + y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_add(numkit_bid32 x,
                              numkit_bid32 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x + y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_add(numkit_bid64 x,
                              numkit_bid64 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x + y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_add(numkit_bid128 x,
                                numkit_bid128 y,
                                int32_t mode,
                                uint32_t *flags);

// Compute `x - y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_sub(numkit_bid32 x,
                              numkit_bid32 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x - y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_sub(numkit_bid64 x,
                              numkit_bid64 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x - y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_sub(numkit_bid128 x,
                                numkit_bid128 y,
                                int32_t mode,
                                uint32_t *flags);

// Compute `x * y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_mul(numkit_bid32 x,
                              numkit_bid32 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x * y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_mul(numkit_bid64 x,
                              numkit_bid64 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x * y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_mul(numkit_bid128 x,
                                numkit_bid128 y,
                                int32_t mode,
                                uint32_t *flags);

// Compute `x / y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_div(numkit_bid32 x,
                              numkit_bid32 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x / y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_div(numkit_bid64 x,
                              numkit_bid64 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x / y`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_div(numkit_bid128 x,
                                numkit_bid128 y,
                                int32_t mode,
                                uint32_t *flags);

// Compute `x * y + z` with one rounding.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_fma(numkit_bid32 x,
                              numkit_bid32 y,
                              numkit_bid32 z,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x * y + z` with one rounding.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_fma(numkit_bid64 x,
                              numkit_bid64 y,
                              numkit_bid64 z,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x * y + z` with one rounding.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_fma(numkit_bid128 x,
                                numkit_bid128 y,
                                numkit_bid128 z,
                                int32_t mode,
                                uint32_t *flags);

// Compute the square root of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_sqrt(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the square root of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_sqrt(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the square root of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_sqrt(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Round `x` to the exponent of `y`. The coefficient of `y` is
// ignored. A result that needs more digits than the format has
// raises `NUMKIT_STATUS_INVALID_OPERATION` and is a NaN.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_quantize(numkit_bid32 x,
                                   numkit_bid32 y,
                                   int32_t mode,
                                   uint32_t *flags);

// Read `len` bytes such as `-1.50`, `1E+3`, `Infinity` or `sNaN12`,
// rounding once. No terminator is needed and none may be counted.
// Malformed text gives a quiet NaN with
// `NUMKIT_STATUS_CONVERSION_SYNTAX` and
// `NUMKIT_STATUS_INVALID_OPERATION`. The locale has no effect.
//
// # Safety
//
// `text` must be null, which reads as empty text, or point to `len`
// readable bytes. `flags` must be null or point to an initialized
// `uint32_t`.
numkit_bid32 numkit_bid32_parse(const char *text,
                                size_t len,
                                int32_t mode,
                                uint32_t *flags);

// Write `x` as text with a terminating zero byte. Returns the length
// without the terminator. If the length is not less than `size` the
// text does not fit and `buf` receives an empty string, never part
// of a number. The text preserves the sign, the exponent and NaN
// diagnostics.
//
// # Safety
//
// `buf` must be null, which only queries the length, or have room for
// `size` bytes.
size_t numkit_bid32_format(numkit_bid32 x, char *buf, size_t size);

// Compare numerical values. Returns a `numkit_order` value. Zeros
// are equal whatever their sign. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for a signaling NaN only.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_order numkit_bid32_compare(numkit_bid32 x,
                                  numkit_bid32 y,
                                  uint32_t *flags);

// Compare numerical values. Returns a `numkit_order` value. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for every NaN, as IEEE 754
// requires of `<` and `>`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_order numkit_bid32_compare_signaling(numkit_bid32 x,
                                            numkit_bid32 y,
                                            uint32_t *flags);

// Compare representations by the IEEE 754 total order, which
// separates signed zeros, exponents and NaN diagnostics. Never
// returns `NUMKIT_UNORDERED`.
numkit_order numkit_bid32_total_order(numkit_bid32 x, numkit_bid32 y);

// Classify a value.
numkit_class numkit_bid32_class(numkit_bid32 x);

// Whether the sign bit is set, including on zeros and NaNs.
bool numkit_bid32_is_negative(numkit_bid32 x);

// Whether the encoding is canonical. Arithmetic returns only
// canonical words.
bool numkit_bid32_is_canonical(numkit_bid32 x);

// Replace a redundant encoding with the canonical one. A coefficient
// that is too large becomes zero.
numkit_bid32 numkit_bid32_canonical(numkit_bid32 x);

// Round `x` to the exponent of `y`. The coefficient of `y` is
// ignored. A result that needs more digits than the format has
// raises `NUMKIT_STATUS_INVALID_OPERATION` and is a NaN.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_quantize(numkit_bid64 x,
                                   numkit_bid64 y,
                                   int32_t mode,
                                   uint32_t *flags);

// Read `len` bytes such as `-1.50`, `1E+3`, `Infinity` or `sNaN12`,
// rounding once. No terminator is needed and none may be counted.
// Malformed text gives a quiet NaN with
// `NUMKIT_STATUS_CONVERSION_SYNTAX` and
// `NUMKIT_STATUS_INVALID_OPERATION`. The locale has no effect.
//
// # Safety
//
// `text` must be null, which reads as empty text, or point to `len`
// readable bytes. `flags` must be null or point to an initialized
// `uint32_t`.
numkit_bid64 numkit_bid64_parse(const char *text,
                                size_t len,
                                int32_t mode,
                                uint32_t *flags);

// Write `x` as text with a terminating zero byte. Returns the length
// without the terminator. If the length is not less than `size` the
// text does not fit and `buf` receives an empty string, never part
// of a number. The text preserves the sign, the exponent and NaN
// diagnostics.
//
// # Safety
//
// `buf` must be null, which only queries the length, or have room for
// `size` bytes.
size_t numkit_bid64_format(numkit_bid64 x, char *buf, size_t size);

// Compare numerical values. Returns a `numkit_order` value. Zeros
// are equal whatever their sign. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for a signaling NaN only.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_order numkit_bid64_compare(numkit_bid64 x,
                                  numkit_bid64 y,
                                  uint32_t *flags);

// Compare numerical values. Returns a `numkit_order` value. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for every NaN, as IEEE 754
// requires of `<` and `>`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_order numkit_bid64_compare_signaling(numkit_bid64 x,
                                            numkit_bid64 y,
                                            uint32_t *flags);

// Compare representations by the IEEE 754 total order, which
// separates signed zeros, exponents and NaN diagnostics. Never
// returns `NUMKIT_UNORDERED`.
numkit_order numkit_bid64_total_order(numkit_bid64 x, numkit_bid64 y);

// Classify a value.
numkit_class numkit_bid64_class(numkit_bid64 x);

// Whether the sign bit is set, including on zeros and NaNs.
bool numkit_bid64_is_negative(numkit_bid64 x);

// Whether the encoding is canonical. Arithmetic returns only
// canonical words.
bool numkit_bid64_is_canonical(numkit_bid64 x);

// Replace a redundant encoding with the canonical one. A coefficient
// that is too large becomes zero.
numkit_bid64 numkit_bid64_canonical(numkit_bid64 x);

// Round `x` to the exponent of `y`. The coefficient of `y` is
// ignored. A result that needs more digits than the format has
// raises `NUMKIT_STATUS_INVALID_OPERATION` and is a NaN.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_quantize(numkit_bid128 x,
                                     numkit_bid128 y,
                                     int32_t mode,
                                     uint32_t *flags);

// Read `len` bytes such as `-1.50`, `1E+3`, `Infinity` or `sNaN12`,
// rounding once. No terminator is needed and none may be counted.
// Malformed text gives a quiet NaN with
// `NUMKIT_STATUS_CONVERSION_SYNTAX` and
// `NUMKIT_STATUS_INVALID_OPERATION`. The locale has no effect.
//
// # Safety
//
// `text` must be null, which reads as empty text, or point to `len`
// readable bytes. `flags` must be null or point to an initialized
// `uint32_t`.
numkit_bid128 numkit_bid128_parse(const char *text,
                                  size_t len,
                                  int32_t mode,
                                  uint32_t *flags);

// Write `x` as text with a terminating zero byte. Returns the length
// without the terminator. If the length is not less than `size` the
// text does not fit and `buf` receives an empty string, never part
// of a number. The text preserves the sign, the exponent and NaN
// diagnostics.
//
// # Safety
//
// `buf` must be null, which only queries the length, or have room for
// `size` bytes.
size_t numkit_bid128_format(numkit_bid128 x, char *buf, size_t size);

// Compare numerical values. Returns a `numkit_order` value. Zeros
// are equal whatever their sign. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for a signaling NaN only.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_order numkit_bid128_compare(numkit_bid128 x,
                                   numkit_bid128 y,
                                   uint32_t *flags);

// Compare numerical values. Returns a `numkit_order` value. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for every NaN, as IEEE 754
// requires of `<` and `>`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_order numkit_bid128_compare_signaling(numkit_bid128 x,
                                             numkit_bid128 y,
                                             uint32_t *flags);

// Compare representations by the IEEE 754 total order, which
// separates signed zeros, exponents and NaN diagnostics. Never
// returns `NUMKIT_UNORDERED`.
numkit_order numkit_bid128_total_order(numkit_bid128 x, numkit_bid128 y);

// Classify a value.
numkit_class numkit_bid128_class(numkit_bid128 x);

// Whether the sign bit is set, including on zeros and NaNs.
bool numkit_bid128_is_negative(numkit_bid128 x);

// Whether the encoding is canonical. Arithmetic returns only
// canonical words.
bool numkit_bid128_is_canonical(numkit_bid128 x);

// Replace a redundant encoding with the canonical one. A coefficient
// that is too large becomes zero.
numkit_bid128 numkit_bid128_canonical(numkit_bid128 x);

// Interpret the bits of a decimal32 interchange word.
numkit_bid32 numkit_bid32_from_bits(uint32_t bits);

// Return the bits of a decimal32 interchange word unchanged.
uint32_t numkit_bid32_to_bits(numkit_bid32 x);

// Interpret the bits of a decimal64 interchange word.
numkit_bid64 numkit_bid64_from_bits(uint64_t bits);

// Return the bits of a decimal64 interchange word unchanged.
uint64_t numkit_bid64_to_bits(numkit_bid64 x);

// Interpret the bits of a decimal128 interchange word, low half first.
numkit_bid128 numkit_bid128_from_bits(uint64_t lo, uint64_t hi);

// Store the halves of a decimal128 interchange word unchanged.
//
// # Safety
//
// `lo` and `hi` must each be null, which skips that half, or point to a
// writable `uint64_t`.
void numkit_bid128_to_bits(numkit_bid128 x, uint64_t *lo, uint64_t *hi);

#ifdef __cplusplus
}  // extern "C"
#endif  // __cplusplus

#endif  /* NUMKIT_H */
