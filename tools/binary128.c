/* Generate raw binary128 oracle values with glibc and check nearest with GCC. */
#define __STDC_WANT_IEC_60559_TYPES_EXT__ 1
#include <stdlib.h>
#include <fenv.h>
#include <inttypes.h>
#include <quadmath.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    const int modes[] = {FE_TONEAREST, FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO};
    const char *inputs[] = {
        "0.1", "0.3", "1", "1.0000000000000000000000000000000001",
        "9007199254740993.0000000000000000001", "1e-4096", "1e4096",
        "3.1415926535897932384626433832795028841971693993751",
        "2.7182818284590452353602874713526624977572470936999",
        "6.47517511943802511092443895822764655e-4966",
        "3.3621031431120935062626778173217526e-4932",
        "1.1897314953572317650857593266280070e4932",
        "1e-5000", "3e-4966", "4e-4966", "2e4932", "1e5000"
    };
    _Static_assert(sizeof(__float128) == sizeof(__uint128_t), "binary128 required");
    puts("# input nearest-even ceiling floor toward-zero");
    for (int neg = 0; neg <= 1; neg++) {
        for (size_t i = 0; i < sizeof(inputs)/sizeof(*inputs); i++) {
            char input[96];
            snprintf(input, sizeof(input), "%s%s", neg ? "-" : "", inputs[i]);
            fputs(input, stdout);
            for (size_t m = 0; m < sizeof(modes)/sizeof(*modes); m++) {
                if (fesetround(modes[m])) return 1;
                char *end;
                __float128 f = strtof128(input, &end);
                /* libquadmath can short-circuit directed modes at extremes. */
                if (m == 0 && f != strtoflt128(input, NULL)) return 1;
                if (*end) return 1;
                __uint128_t raw;
                memcpy(&raw, &f, sizeof(raw));
                printf(" %016" PRIx64 "%016" PRIx64, (uint64_t)(raw >> 64), (uint64_t)raw);
            }
            putchar('\n');
        }
    }
    return ferror(stdout);
}
