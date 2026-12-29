/* Compile only. See ABI.md for the target triples and the two candidate
 * signatures. Consume both parts so the compiler must retrieve the flags. */
#include "numkit.h"

#define PROBE(N)                                                                                  \
    typedef numkit_bid##N word##N;                                                                \
    extern word##N sticky##N(word##N, word##N, int32_t, uint32_t *);                              \
    extern void consume##N(word##N, uint32_t);                                                     \
    void result##N(word##N x, word##N y) {                                                        \
        numkit_bid##N##_result r = numkit_bid##N##_add(x, y, NUMKIT_ROUNDING_DOWN);               \
        consume##N(r.value, r.flags);                                                             \
    }                                                                                             \
    void pointer##N(word##N x, word##N y) {                                                       \
        uint32_t flags = 0;                                                                       \
        word##N z = sticky##N(x, y, NUMKIT_ROUNDING_DOWN, &flags);                                \
        consume##N(z, flags);                                                                     \
    }

PROBE(32)
PROBE(64)
PROBE(128)

extern void consume_scaled(numkit_scaled128, numkit_error);

void result_scaled(numkit_scaled128 x, numkit_scaled128 y) {
    numkit_scaled128_result r = numkit_scaled128_add(x, y);
    consume_scaled(r.value, r.error);
}
