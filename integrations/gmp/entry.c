/* Linked only into the MPFR probe. This file is compiled without
 * -finstrument-functions to avoid instrumenting the hooks themselves. */
#include "trace.h"
extern void mpfr_free_cache(void);

__attribute__((visibility("hidden")))
void __cyg_profile_func_enter(void *function, void *caller) {
    if (function == (void *)mpfr_free_cache) {
        TRACE("mpfr.cleanup");
        return;
    }
    (void)caller;
    TRACE("mpfr.entry");
}
__attribute__((visibility("hidden")))
void __cyg_profile_func_exit(void *function, void *caller) {
    (void)function;
    (void)caller;
}
