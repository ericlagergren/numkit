/* Compile without a target C library, or include in the native ABI tests. */
#include "numkit.h"

#ifdef __cplusplus
#define LAYOUT(test) static_assert(test, #test)
#else
#include <stdalign.h>
#define LAYOUT(test) _Static_assert(test, #test)
#endif

LAYOUT(sizeof(numkit_order) == 4 && sizeof(numkit_class) == 4);
LAYOUT(sizeof(numkit_rounding) == 4 && sizeof(numkit_error) == 4);
LAYOUT(sizeof(numkit_bid32) == 4 && alignof(numkit_bid32) == alignof(uint32_t));
LAYOUT(sizeof(numkit_bid64) == 8 && alignof(numkit_bid64) == alignof(uint64_t));
LAYOUT(sizeof(numkit_bid128) == 16 && alignof(numkit_bid128) == alignof(uint64_t));
LAYOUT(offsetof(numkit_bid128, lo) == 0 && offsetof(numkit_bid128, hi) == 8);
LAYOUT(sizeof(numkit_scaled128) == 24 && alignof(numkit_scaled128) == alignof(uint64_t));
LAYOUT(offsetof(numkit_scaled128, lo) == 0 && offsetof(numkit_scaled128, hi) == 8);
LAYOUT(offsetof(numkit_scaled128, scale) == 16 && offsetof(numkit_scaled128, reserved) == 20);

/* A final status or error takes four bytes. With 8-byte alignment it
 * requires another four bytes of tail padding. i686 needs no padding. */
#define WIDE_SIZE(n) ((n) + (alignof(uint64_t) == 8 ? 8 : 4))
#define RESULT(type, member, offset, size) \
    LAYOUT(offsetof(type, member) == (offset)); \
    LAYOUT(sizeof(type) == (size))

RESULT(numkit_bid32_result, flags, 4, 8);
RESULT(numkit_bid64_result, flags, 8, WIDE_SIZE(8));
RESULT(numkit_bid128_result, flags, 16, WIDE_SIZE(16));
RESULT(numkit_bid32_checked, error, 4, 8);
RESULT(numkit_bid64_checked, error, 8, WIDE_SIZE(8));
RESULT(numkit_bid128_checked, error, 16, WIDE_SIZE(16));
RESULT(numkit_comparison, flags, 4, 8);
RESULT(numkit_bid32_sincos_result, flags, 8, 12);
RESULT(numkit_bid64_sincos_result, flags, 16, WIDE_SIZE(16));
RESULT(numkit_bid128_sincos_result, flags, 32, WIDE_SIZE(32));
RESULT(numkit_scaled128_result, error, 24, WIDE_SIZE(24));
RESULT(numkit_rational32_result, error, 8, 12);
RESULT(numkit_rational64_result, error, 16, WIDE_SIZE(16));
RESULT(numkit_rational128_result, error, 32, WIDE_SIZE(32));
RESULT(numkit_rational256_result, error, 64, WIDE_SIZE(64));
RESULT(numkit_decimal_result, flags, sizeof(void *), 2 * sizeof(void *));
LAYOUT(offsetof(numkit_decimal_log_gamma_result, sign) == sizeof(void *));
RESULT(numkit_decimal_log_gamma_result, flags, sizeof(void *) + 4, sizeof(void *) + 8);
RESULT(numkit_rational_result, error, sizeof(void *), 2 * sizeof(void *));

#undef RESULT
#undef WIDE_SIZE
#undef LAYOUT
