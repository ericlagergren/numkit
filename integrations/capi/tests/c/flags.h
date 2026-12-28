/* Expected conditions, for the functions that raise any. */
#ifndef FLAGS_H
#define FLAGS_H

#include "vectors.h"

static uint32_t flags_field(const char *text) {
    return (uint32_t)hex(text, strlen(text));
}

#endif
