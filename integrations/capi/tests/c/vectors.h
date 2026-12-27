/* Read vector files. The including program defines run and finish. */
#ifndef VECTORS_H
#define VECTORS_H

#include "check.h"

/* Check one line, given the name of the function and the other fields. */
static void run(const char *name, char **field, size_t fields);
/* Check that no function was left out. */
static void finish(void);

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
            char *field[8];
            size_t fields = 0;
            for (char *at = strtok(line, " \n"); at != NULL; at = strtok(NULL, " \n")) {
                REQUIRE(fields < COUNT(field));
                field[fields++] = at;
            }
            REQUIRE(fields > 2);
            run(field[0], field + 1, fields - 1);
        }
        CHECK(check_line > 0 && ferror(file) == 0 && fclose(file) == 0);
        printf("%s: %lu lines\n", argv[i], check_line);
    }
    check_line = 0;
    finish();
    return check_result();
}

#endif
