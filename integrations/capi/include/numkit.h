// C interface to numkit. cbindgen 0.29.4 generates this file from src/.
// Edit the Rust source and run the command in README.md instead.
//
// Every function is reentrant and keeps no state between calls. Functions
// that take `flags` add NUMKIT_STATUS_* bits to `*flags` and never clear any.
// Test them against a mask of your own to trap a condition. `mode` is a
// numkit_rounding value. Any other number gives a quiet NaN with
// NUMKIT_STATUS_INVALID_CONTEXT, or NUMKIT_ERROR_INVALID_ROUNDING.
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
#define NUMKIT_STATUS_INTERNAL 2147483648u

// Bytes that hold any formatted decimal32, including the terminator.
#define NUMKIT_BID32_TEXT_SIZE 16

// Bytes that hold any formatted decimal64, including the terminator.
#define NUMKIT_BID64_TEXT_SIZE 25

// Bytes that hold any formatted decimal128, including the terminator.
#define NUMKIT_BID128_TEXT_SIZE 43

// Bytes that hold any formatted `numkit_scaled128`, including the
// terminator.
#define NUMKIT_SCALED128_TEXT_SIZE 54

// Largest precision of a `numkit_decimal` operation.
#define NUMKIT_MAX_PRECISION 10000000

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

// Result of a fixed-point function.
enum numkit_error
#if defined(__cplusplus) || __STDC_VERSION__ >= 202311L
  : int32_t
#endif // defined(__cplusplus) || __STDC_VERSION__ >= 202311L
 {
  // Success.
  NUMKIT_ERROR_NONE = 0,
  // The result does not fit the coefficient or the scale.
  NUMKIT_ERROR_RANGE = 1,
  // An exact result was required and cannot be represented.
  NUMKIT_ERROR_INEXACT = 2,
  // The text is an infinity or a NaN.
  NUMKIT_ERROR_NON_FINITE = 3,
  // The text is malformed.
  NUMKIT_ERROR_INVALID = 4,
  // The divisor is zero.
  NUMKIT_ERROR_DIVISION_BY_ZERO = 5,
  // The rounding mode is not one of the `numkit_rounding` values.
  NUMKIT_ERROR_INVALID_ROUNDING = 6,
  // A pointer that must not be null is null.
  NUMKIT_ERROR_NULL_POINTER = 7,
  // A defect in numkit was contained. Please report it.
  NUMKIT_ERROR_INTERNAL = 8,
};
#ifndef __cplusplus
#if __STDC_VERSION__ >= 202311L
typedef enum numkit_error numkit_error;
#else
typedef int32_t numkit_error;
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

// An immutable decimal of any precision, behind a pointer.
//
// A function that returns a pointer never returns null and passes ownership
// to the caller, who releases it once with `numkit_decimal_free`. A failed
// operation returns a NaN, which must be released too. Several threads may
// read one value.
typedef struct numkit_decimal numkit_decimal;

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

// A decimal with a signed 128-bit coefficient and a scale chosen at run
// time. The value is `coefficient * 10^(-scale)`.
//
// Size 24, alignment of `uint64_t`. The coefficient is in two's
// complement. Every coefficient and scale is valid. Different members can
// hold equal values, such as 1.5 and 1.50.
typedef struct {
  // Bits 0 through 63 of the coefficient.
  uint64_t lo;
  // Bits 64 through 127 of the coefficient, with the sign on top.
  uint64_t hi;
  // Number of decimal places. May be negative.
  int32_t scale;
  // Keeps the size at 24 bytes on every platform. Functions ignore it,
  // even if it is uninitialized, and return zero.
  uint32_t reserved;
} numkit_scaled128;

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

// Round `x`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_round(const numkit_decimal *x,
                                     uint32_t precision,
                                     int32_t mode,
                                     uint32_t *flags);

// Compute `x + y`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_add(const numkit_decimal *x,
                                   const numkit_decimal *y,
                                   uint32_t precision,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute `x - y`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_sub(const numkit_decimal *x,
                                   const numkit_decimal *y,
                                   uint32_t precision,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute `x * y`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_mul(const numkit_decimal *x,
                                   const numkit_decimal *y,
                                   uint32_t precision,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute `x / y`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_div(const numkit_decimal *x,
                                   const numkit_decimal *y,
                                   uint32_t precision,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute `x * y + z`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_fma(const numkit_decimal *x,
                                   const numkit_decimal *y,
                                   const numkit_decimal *z,
                                   uint32_t precision,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute the square root of `x`.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_sqrt(const numkit_decimal *x,
                                    uint32_t precision,
                                    int32_t mode,
                                    uint32_t *flags);

// Round `x` to the exponent of `y`. A result that needs more digits than
// `precision` raises `NUMKIT_STATUS_INVALID_OPERATION` and is a NaN.
//
// Rounds once to `precision` digits, from 1 to
// `NUMKIT_MAX_PRECISION`. The caller owns the result.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_quantize(const numkit_decimal *x,
                                        const numkit_decimal *y,
                                        uint32_t precision,
                                        int32_t mode,
                                        uint32_t *flags);

// Read `len` bytes such as `-1.50` or `1E+3`, keeping every digit. No
// terminator is needed and none may be counted. Malformed text and adjusted
// exponents beyond the range give a quiet NaN with
// `NUMKIT_STATUS_CONVERSION_SYNTAX` and `NUMKIT_STATUS_INVALID_OPERATION`.
// The locale has no effect. The caller owns the result.
//
// # Safety
//
// `text` must be null, which reads as empty text, or point to `len` readable
// bytes. `flags` must be null or point to an initialized `uint32_t`.
numkit_decimal *numkit_decimal_parse(const char *text,
                                     size_t len,
                                     uint32_t *flags);

// Copy a value. The caller owns the result.
//
// # Safety
//
// `x` must be null, which reads as a quiet NaN, or a pointer from this
// library that has not been released.
numkit_decimal *numkit_decimal_clone(const numkit_decimal *x);

// Release a value.
//
// # Safety
//
// `x` must be null, which does nothing, or a pointer from this library that
// has not been released. Nothing may use it afterwards.
void numkit_decimal_free(numkit_decimal *x);

// Write `x` as text with a terminating zero byte. Returns the length without
// the terminator. If the length is not less than `size` the text does not
// fit and `buf` receives an empty string, never part of a number. The text
// has no maximum length.
//
// # Safety
//
// `x` must be null, which reads as a quiet NaN, or a pointer from this
// library that has not been released. `buf` must be null, which only queries
// the length, or have room for `size` bytes.
size_t numkit_decimal_format(const numkit_decimal *x, char *buf, size_t size);

// Compare numerical values. Returns a `numkit_order` value. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for a signaling NaN only.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_order numkit_decimal_compare(const numkit_decimal *x,
                                    const numkit_decimal *y,
                                    uint32_t *flags);

// Compare numerical values. Returns a `numkit_order` value. Raises
// `NUMKIT_STATUS_INVALID_OPERATION` for every NaN.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN and raises
// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
// library that has not been released. `flags` must be null or point
// to an initialized `uint32_t`.
numkit_order numkit_decimal_compare_signaling(const numkit_decimal *x,
                                              const numkit_decimal *y,
                                              uint32_t *flags);

// Compare representations by the order of `numkit_bid64_total_order`.
//
// # Safety
//
// Each operand must be null, which reads as a quiet NaN, or a pointer from
// this library that has not been released.
numkit_order numkit_decimal_total_order(const numkit_decimal *x,
                                        const numkit_decimal *y);

// Classify a value. No value of this type is subnormal.
//
// # Safety
//
// `x` must be null, which reads as a quiet NaN, or a pointer from this
// library that has not been released.
numkit_class numkit_decimal_class(const numkit_decimal *x);

// Whether the sign bit is set, including on zeros and NaNs.
//
// # Safety
//
// `x` must be null, which reads as a quiet NaN, or a pointer from this
// library that has not been released.
bool numkit_decimal_is_negative(const numkit_decimal *x);

// Compute the real cube root of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_cbrt(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the real cube root of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_cbrt(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the real cube root of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_cbrt(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute `e^x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_exp(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute `e^x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_exp(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute `e^x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_exp(numkit_bid128 x, int32_t mode, uint32_t *flags);

// Compute `2^x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_exp2(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute `2^x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_exp2(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute `2^x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_exp2(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute `e^x - 1` without cancellation near zero.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_expm1(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute `e^x - 1` without cancellation near zero.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_expm1(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute `e^x - 1` without cancellation near zero.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_expm1(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the natural logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_log(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the natural logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_log(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the natural logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_log(numkit_bid128 x, int32_t mode, uint32_t *flags);

// Compute the natural logarithm of `1 + x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_log1p(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the natural logarithm of `1 + x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_log1p(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the natural logarithm of `1 + x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_log1p(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the base-two logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_log2(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the base-two logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_log2(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the base-two logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_log2(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the base-ten logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_log10(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the base-ten logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_log10(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the base-ten logarithm of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_log10(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the logarithm of `x` to the base `y`, which must be positive,
// finite and other than one.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_log_base(numkit_bid32 x,
                                   numkit_bid32 y,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute the logarithm of `x` to the base `y`, which must be positive,
// finite and other than one.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_log_base(numkit_bid64 x,
                                   numkit_bid64 y,
                                   int32_t mode,
                                   uint32_t *flags);

// Compute the logarithm of `x` to the base `y`, which must be positive,
// finite and other than one.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_log_base(numkit_bid128 x,
                                     numkit_bid128 y,
                                     int32_t mode,
                                     uint32_t *flags);

// Compute `x^y` as defined by General Decimal Arithmetic. A negative
// base needs an integral exponent.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_pow(numkit_bid32 x,
                              numkit_bid32 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x^y` as defined by General Decimal Arithmetic. A negative
// base needs an integral exponent.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_pow(numkit_bid64 x,
                              numkit_bid64 y,
                              int32_t mode,
                              uint32_t *flags);

// Compute `x^y` as defined by General Decimal Arithmetic. A negative
// base needs an integral exponent.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_pow(numkit_bid128 x,
                                numkit_bid128 y,
                                int32_t mode,
                                uint32_t *flags);

// Compute `e^(y ln x)`, the IEEE 754 `powr`. Negative bases, `0^0`,
// `inf^0` and `1^inf` are invalid.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_powr(numkit_bid32 x,
                               numkit_bid32 y,
                               int32_t mode,
                               uint32_t *flags);

// Compute `e^(y ln x)`, the IEEE 754 `powr`. Negative bases, `0^0`,
// `inf^0` and `1^inf` are invalid.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_powr(numkit_bid64 x,
                               numkit_bid64 y,
                               int32_t mode,
                               uint32_t *flags);

// Compute `e^(y ln x)`, the IEEE 754 `powr`. Negative bases, `0^0`,
// `inf^0` and `1^inf` are invalid.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_powr(numkit_bid128 x,
                                 numkit_bid128 y,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the sine of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_sin(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the sine of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_sin(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the sine of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_sin(numkit_bid128 x, int32_t mode, uint32_t *flags);

// Compute the cosine of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_cos(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the cosine of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_cos(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the cosine of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_cos(numkit_bid128 x, int32_t mode, uint32_t *flags);

// Compute the tangent of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_tan(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the tangent of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_tan(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the tangent of `x` radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_tan(numkit_bid128 x, int32_t mode, uint32_t *flags);

// Compute the sine of `x` half turns, `sin(pi x)`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_sinpi(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the sine of `x` half turns, `sin(pi x)`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_sinpi(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the sine of `x` half turns, `sin(pi x)`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_sinpi(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the cosine of `x` half turns, `cos(pi x)`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_cospi(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the cosine of `x` half turns, `cos(pi x)`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_cospi(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the cosine of `x` half turns, `cos(pi x)`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_cospi(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the inverse sine of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_asin(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the inverse sine of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_asin(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the inverse sine of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_asin(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the inverse cosine of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_acos(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the inverse cosine of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_acos(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the inverse cosine of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_acos(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the inverse tangent of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_atan(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the inverse tangent of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_atan(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the inverse tangent of `x` in radians.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_atan(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the angle in radians of the point with ordinate `y` and
// abscissa `x`. The arguments have the order of `atan2` in C.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_atan2(numkit_bid32 y,
                                numkit_bid32 x,
                                int32_t mode,
                                uint32_t *flags);

// Compute the angle in radians of the point with ordinate `y` and
// abscissa `x`. The arguments have the order of `atan2` in C.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_atan2(numkit_bid64 y,
                                numkit_bid64 x,
                                int32_t mode,
                                uint32_t *flags);

// Compute the angle in radians of the point with ordinate `y` and
// abscissa `x`. The arguments have the order of `atan2` in C.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_atan2(numkit_bid128 y,
                                  numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the hyperbolic sine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_sinh(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the hyperbolic sine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_sinh(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the hyperbolic sine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_sinh(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the hyperbolic cosine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_cosh(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the hyperbolic cosine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_cosh(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the hyperbolic cosine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_cosh(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the hyperbolic tangent of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_tanh(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the hyperbolic tangent of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_tanh(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the hyperbolic tangent of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_tanh(numkit_bid128 x,
                                 int32_t mode,
                                 uint32_t *flags);

// Compute the inverse hyperbolic sine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_asinh(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the inverse hyperbolic sine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_asinh(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the inverse hyperbolic sine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_asinh(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the inverse hyperbolic cosine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_acosh(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the inverse hyperbolic cosine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_acosh(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the inverse hyperbolic cosine of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_acosh(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the inverse hyperbolic tangent of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid32 numkit_bid32_atanh(numkit_bid32 x, int32_t mode, uint32_t *flags);

// Compute the inverse hyperbolic tangent of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid64 numkit_bid64_atanh(numkit_bid64 x, int32_t mode, uint32_t *flags);

// Compute the inverse hyperbolic tangent of `x`.
//
// # Safety
//
// `flags` must be null or point to an initialized `uint32_t`.
numkit_bid128 numkit_bid128_atanh(numkit_bid128 x,
                                  int32_t mode,
                                  uint32_t *flags);

// Compute the sine and the cosine of `x` radians together.
// `flags` receives the conditions of both.
//
// # Safety
//
// `sin` and `cos` must each be null, which skips that result, or
// point to a writable value. `flags` must be null or point to an
// initialized `uint32_t`.
void numkit_bid32_sincos(numkit_bid32 x,
                         int32_t mode,
                         numkit_bid32 *sin,
                         numkit_bid32 *cos,
                         uint32_t *flags);

// Compute the sine and the cosine of `x` radians together.
// `flags` receives the conditions of both.
//
// # Safety
//
// `sin` and `cos` must each be null, which skips that result, or
// point to a writable value. `flags` must be null or point to an
// initialized `uint32_t`.
void numkit_bid64_sincos(numkit_bid64 x,
                         int32_t mode,
                         numkit_bid64 *sin,
                         numkit_bid64 *cos,
                         uint32_t *flags);

// Compute the sine and the cosine of `x` radians together.
// `flags` receives the conditions of both.
//
// # Safety
//
// `sin` and `cos` must each be null, which skips that result, or
// point to a writable value. `flags` must be null or point to an
// initialized `uint32_t`.
void numkit_bid128_sincos(numkit_bid128 x,
                          int32_t mode,
                          numkit_bid128 *sin,
                          numkit_bid128 *cos,
                          uint32_t *flags);

// Compute `x + y` exactly at the finer scale. Trailing zeros are dropped
// only if the coefficient would not fit.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_add(numkit_scaled128 x,
                                  numkit_scaled128 y,
                                  numkit_scaled128 *out);

// Compute `x - y` exactly at the finer scale. Trailing zeros are dropped
// only if the coefficient would not fit.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_sub(numkit_scaled128 x,
                                  numkit_scaled128 y,
                                  numkit_scaled128 *out);

// Compute `x * y` at the sum of the scales, rounding only if the
// coefficient would not fit.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_mul(numkit_scaled128 x,
                                  numkit_scaled128 y,
                                  int32_t mode,
                                  numkit_scaled128 *out);

// Compute `x * y`, or return `NUMKIT_ERROR_INEXACT`.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_mul_exact(numkit_scaled128 x,
                                        numkit_scaled128 y,
                                        numkit_scaled128 *out);

// Compute `x / y` with as many digits as fit if the quotient is inexact.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_div(numkit_scaled128 x,
                                  numkit_scaled128 y,
                                  int32_t mode,
                                  numkit_scaled128 *out);

// Compute `x / y` rounded once to `scale` decimal places.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_div_to(numkit_scaled128 x,
                                     numkit_scaled128 y,
                                     int32_t scale,
                                     int32_t mode,
                                     numkit_scaled128 *out);

// Compute `x / y`, or return `NUMKIT_ERROR_INEXACT`.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_div_exact(numkit_scaled128 x,
                                        numkit_scaled128 y,
                                        numkit_scaled128 *out);

// Compute `x * y / z` rounded once to `scale` decimal places. The
// product need not fit.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_mul_div_to(numkit_scaled128 x,
                                         numkit_scaled128 y,
                                         numkit_scaled128 z,
                                         int32_t scale,
                                         int32_t mode,
                                         numkit_scaled128 *out);

// Compute the exact remainder of `x / y` with the sign of `x`.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_rem(numkit_scaled128 x,
                                  numkit_scaled128 y,
                                  numkit_scaled128 *out);

// Negate `x`.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_neg(numkit_scaled128 x, numkit_scaled128 *out);

// Round `x` to `scale` decimal places.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_rescale(numkit_scaled128 x,
                                      int32_t scale,
                                      int32_t mode,
                                      numkit_scaled128 *out);

// Change the scale of `x`, or return `NUMKIT_ERROR_INEXACT` if that
// would discard a nonzero digit.
//
// # Safety
//
// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_rescale_exact(numkit_scaled128 x,
                                            int32_t scale,
                                            numkit_scaled128 *out);

// Construct `coefficient * 10^(-scale)`. Fill in the members of the struct
// for a wider coefficient.
numkit_scaled128 numkit_scaled128_new(int64_t coefficient, int32_t scale);

// Compare numerical values. Returns a `numkit_order` value other than
// `NUMKIT_ORDER_UNORDERED`.
numkit_order numkit_scaled128_compare(numkit_scaled128 x, numkit_scaled128 y);

// Read `len` bytes such as `-1.50` or `1E+3`, rounding only if the
// coefficient would not fit. No terminator is needed and none may be
// counted. The locale has no effect.
//
// # Safety
//
// `text` must be null, which reads as empty text, or point to `len` readable
// bytes. `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_parse(const char *text,
                                    size_t len,
                                    int32_t mode,
                                    numkit_scaled128 *out);

// Read `len` bytes such as `-1.50` or `1E+3`, or return
// `NUMKIT_ERROR_INEXACT` if the digits do not fit. No terminator is needed
// and none may be counted. The locale has no effect.
//
// # Safety
//
// `text` must be null, which reads as empty text, or point to `len` readable
// bytes. `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
// point to a writable value.
numkit_error numkit_scaled128_parse_exact(const char *text,
                                          size_t len,
                                          numkit_scaled128 *out);

// Write `x` as text with a terminating zero byte. Returns the length without
// the terminator. If the length is not less than `size` the text does not
// fit and `buf` receives an empty string, never part of a number. The text
// preserves the scale.
//
// # Safety
//
// `buf` must be null, which only queries the length, or have room for `size`
// bytes.
size_t numkit_scaled128_format(numkit_scaled128 x, char *buf, size_t size);

#ifdef __cplusplus
}  // extern "C"
#endif  // __cplusplus

#endif  /* NUMKIT_H */
