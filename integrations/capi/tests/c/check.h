/* Assertions shared by the C tests. The files also compile as C++. */
#ifndef CHECK_H
#define CHECK_H

/* First, to see that the header needs nothing else. */
#include "numkit.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define COUNT(array) (sizeof(array) / sizeof(array)[0])

/* Line of the vector file under test, or 0. */
static unsigned long check_line;
static unsigned long check_failures;

static bool check(bool ok, const char *file, int line, const char *text) {
    if (!ok) {
        check_failures++;
        fprintf(stderr, "%s:%d: vector %lu: %s\n", file, line, check_line, text);
    }
    return ok;
}

static void check_same(const void *a, const void *b, size_t size, const char *file, int line) {
    if (memcmp(a, b, size) != 0) {
        check_failures++;
        fprintf(stderr, "%s:%d: vector %lu: got", file, line, check_line);
        for (size_t i = 0; i < 2 * size; i++) {
            const unsigned char *bytes = (const unsigned char *)(i < size ? a : b);
            fprintf(stderr, "%s%02x", i == size ? ", expected " : i == 0 ? " " : "",
                    (unsigned)bytes[i % size]);
        }
        fprintf(stderr, " in memory order\n");
    }
}

static int check_result(void) {
    fflush(stdout);
    return check_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}

/* Report a failure and go on. */
#define CHECK(condition) (void)check((condition), __FILE__, __LINE__, #condition)
/* Report a failure and stop. */
#define REQUIRE(condition)                                                                         \
    do {                                                                                           \
        if (!check((condition), __FILE__, __LINE__, #condition)) {                                 \
            exit(EXIT_FAILURE);                                                                    \
        }                                                                                          \
    } while (0)
/* Compare the bytes of two variables of one type. */
#define CHECK_SAME(a, b) check_same(&(a), &(b), sizeof(a), __FILE__, __LINE__)

#endif
