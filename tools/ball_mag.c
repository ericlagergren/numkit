/* Reference for ball_cost --mag-input. Keep decimal midpoints fixed and
   replace just the radius recurrence with FLINT's Arb magnitudes. */
#include <stdio.h>
#include <stdlib.h>
#include <flint/arf.h>
#include <flint/fmpq.h>

static void fail(const char *message)
{
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

/* Exact nonnegative fractions from the probe fit in 4096 characters. */
static void read_bound(mag_t bound, fmpq_t exact)
{
    char token[4097];
    if (scanf("%4096s", token) != 1 || fmpq_set_str(exact, token, 10) != 0 ||
        fmpq_sgn(exact) < 0)
        fail("invalid fraction");

    arf_t x;
    arf_init(x);
    arf_set_fmpq(x, exact, 128, ARF_RND_CEIL);
    arf_get_mag(bound, x);
    arf_clear(x);

    fmpq_t stored;
    fmpq_init(stored);
    mag_get_fmpq(stored, bound);
    if (fmpq_cmp(stored, exact) < 0)
        fail("inward conversion");
    fmpq_clear(stored);
}

static void chain(int steps)
{
    enum { R, A, B, S, ERROR, TEMP, COUNT };
    mag_t m[COUNT];
    fmpq_t q[COUNT];
    for (int i = 0; i < COUNT; i++) {
        mag_init(m[i]);
        fmpq_init(q[i]);
    }

    read_bound(m[R], q[R]);
    for (int i = 0; i < steps; i++) {
        for (int j = A; j <= ERROR; j++)
            read_bound(m[j], q[j]);

        /* Check against the exact spread using the preceding stored
           radius, before charging any rounding of this step's inputs. */
        mag_get_fmpq(q[R], m[R]);
        fmpq_addmul(q[ERROR], q[A], q[S]);
        fmpq_addmul(q[ERROR], q[B], q[R]);
        fmpq_addmul(q[ERROR], q[R], q[S]);

        mag_mul(m[TEMP], m[A], m[S]);
        mag_addmul(m[TEMP], m[B], m[R]);
        mag_addmul(m[TEMP], m[R], m[S]);
        mag_add(m[R], m[TEMP], m[ERROR]);
        mag_get_fmpq(q[TEMP], m[R]);
        if (fmpq_cmp(q[TEMP], q[ERROR]) < 0)
            fail("inward radius update");
    }

    /* Print the exact dyadic width, even outside the binary64 range. */
    fmpq_mul_2exp(q[R], q[TEMP], 1);
    fmpq_print(q[R]);
    putchar('\n');
    for (int i = 0; i < COUNT; i++) {
        fmpq_clear(q[i]);
        mag_clear(m[i]);
    }
}

int main(void)
{
    char name[16];
    int digits, steps;
    fprintf(stderr, "FLINT %s, MAG_BITS=%d, sizeof(mag_t)=%zu\n",
            flint_version, MAG_BITS, sizeof(mag_t));
    puts("case,precision,steps,width");
    for (int i = 0; i < 12; i++) {
        if (scanf("%15s%d%d", name, &digits, &steps) != 3 || steps <= 0)
            fail("missing chain");
        printf("%s,%d,%d,", name, digits, steps);
        chain(steps);
    }
    if (scanf("%15s", name) != EOF)
        fail("extra input");
    flint_cleanup();
    return 0;
}
