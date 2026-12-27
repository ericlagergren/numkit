/* Run every line of the vector files through the library. */
#include "check.h"

/* A bit the library does not define, to see that flags accumulate. */
#define EARLIER ((uint32_t)0x40000000)

static uint64_t hex(const char *text, size_t digits) {
    static const char symbols[] = "0123456789abcdef";
    uint64_t value = 0;
    for (size_t i = 0; i < digits; i++) {
        const char *at = strchr(symbols, text[i]);
        REQUIRE(text[i] != 0 && at != NULL);
        value = value << 4 | (uint64_t)(at - symbols);
    }
    return value;
}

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

/* Format into every size around the length. The heap block ends with the
 * buffer, so a memory checker sees an overrun too. */
static void check_format(size_t (*format)(const void *, char *, size_t), const void *x,
                         const char *expected) {
    size_t length = strlen(expected);
    CHECK(format(x, NULL, 0) == length);
    CHECK(format(x, NULL, 100) == length);
    for (size_t size = 0; size < length + 3; size++) {
        char *block = (char *)malloc(size + 1);
        REQUIRE(block != NULL);
        memset(block, '#', size + 1);
        char *buf = block + 1;
        CHECK(format(x, buf, size) == length);
        size_t used = size > length ? length + 1 : size > 0 ? 1 : 0;
        CHECK(size == 0 || strcmp(buf, size > length ? expected : "") == 0);
        CHECK(block[0] == '#');
        for (size_t i = used; i < size; i++) {
            CHECK(buf[i] == '#');
        }
        free(block);
    }
}

#define N 32
#include "width.h"
#define N 64
#include "width.h"
#define N 128
#include "width.h"

static void run(char *line) {
    char *field[8];
    size_t fields = 0;
    for (char *at = strtok(line, " \n"); at != NULL; at = strtok(NULL, " \n")) {
        REQUIRE(fields < COUNT(field));
        field[fields++] = at;
    }
    REQUIRE(fields > 1);
    char *name = field[0];
    if (strncmp(name, "bid32_", 6) == 0) {
        run32(name + 6, field + 1, fields - 1);
    } else if (strncmp(name, "bid64_", 6) == 0) {
        run64(name + 6, field + 1, fields - 1);
    } else {
        REQUIRE(strncmp(name, "bid128_", 7) == 0);
        run128(name + 7, field + 1, fields - 1);
    }
}

int main(int argc, char **argv) {
    static char line[1024];
    REQUIRE(argc > 1);
    for (int i = 1; i < argc; i++) {
        FILE *file = fopen(argv[i], "r");
        REQUIRE(file != NULL);
        check_line = 0;
        while (fgets(line, (int)sizeof line, file) != NULL) {
            check_line++;
            REQUIRE(strchr(line, '\n') != NULL);
            run(line);
        }
        CHECK(check_line > 0 && ferror(file) == 0 && fclose(file) == 0);
        printf("%s: %lu lines\n", argv[i], check_line);
    }
    check_line = 0;
    finish32();
    finish64();
    finish128();
    return check_result();
}
