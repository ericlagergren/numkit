/* Expected conditions, for the functions that raise any. */
#ifndef FLAGS_H
#define FLAGS_H

#include "vectors.h"

/* A bit the library does not define, to see that flags accumulate. */
#define EARLIER ((uint32_t)0x40000000)

static uint32_t flags_field(const char *text) {
    return EARLIER | (uint32_t)hex(text, strlen(text));
}

#endif
