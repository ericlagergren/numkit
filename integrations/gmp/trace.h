/* One append per event per process, including processes that later abort.
 * Each test has its own file. Avoid per-operation I/O in hot loops. */
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>

static void trace_event(atomic_flag *seen, const char *event) {
    if (atomic_flag_test_and_set_explicit(seen, memory_order_relaxed)) return;
    const char *path = getenv("NUMKIT_EVENTS");
    if (!path) return;
    FILE *f = fopen(path, "a");
    if (!f || fprintf(f, "%s\n", event) < 0 || fclose(f)) abort();
}
#define TRACE(name) do { \
    static atomic_flag seen = ATOMIC_FLAG_INIT; \
    trace_event(&seen, name); \
} while (0)
