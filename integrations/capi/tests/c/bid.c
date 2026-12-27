/* Check the floating-point functions against vector files. */
#include "vectors.h"

/* A bit the library does not define, to see that flags accumulate. */
#define EARLIER ((uint32_t)0x40000000)

static uint32_t flags_field(const char *text) {
    return EARLIER | (uint32_t)hex(text, strlen(text));
}

static numkit_bid32 word32(const char *text) {
    REQUIRE(strlen(text) == 8);
    return numkit_bid32_from_bits((uint32_t)hex(text, 8));
}

static numkit_bid64 word64(const char *text) {
    REQUIRE(strlen(text) == 16);
    return numkit_bid64_from_bits(hex(text, 16));
}

static numkit_bid128 word128(const char *text) {
    REQUIRE(strlen(text) == 32);
    return numkit_bid128_from_bits(hex(text + 16, 16), hex(text, 16));
}

#define N 32
#include "width.h"
#define N 64
#include "width.h"
#define N 128
#include "width.h"

static void run(const char *name, char **field, size_t fields) {
    if (strncmp(name, "bid32_", 6) == 0) {
        run32(name + 6, field, fields);
    } else if (strncmp(name, "bid64_", 6) == 0) {
        run64(name + 6, field, fields);
    } else {
        REQUIRE(strncmp(name, "bid128_", 7) == 0);
        run128(name + 7, field, fields);
    }
}

static void finish(void) {
    finish32();
    finish64();
    finish128();
}
