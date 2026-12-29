/* C-locale fixed-point stream output. Buffer the complete result so an
 * unsupported field never leaves a partially formatted line. No part of
 * the caller's format string is passed to a native printf function. */
enum { PRINT_LIMIT = 1000000 };

struct print_buffer {
    char *data;
    size_t used, capacity;
};

static char *print_reserve(struct print_buffer *buf, size_t size) {
    if (size > PRINT_LIMIT - buf->used) unsupported("formatted output length");
    if (buf->used + size > buf->capacity) {
        size_t cap = 2 * (buf->used + size);
        buf->capacity = cap > PRINT_LIMIT ? PRINT_LIMIT : cap;
        buf->data = realloc(buf->data, buf->capacity);
        if (!buf->data) abort();
    }
    char *out = buf->data + buf->used;
    buf->used += size;
    return out;
}

/* Round |x| * 10^p once from the exact significand, with the sign
 * supplied to quotient for directed rounding. Keep arithmetic flags
 * untouched. Bound both shifts before expanding a sparse exponent. */
static char *fixed_digits(mpfr_srcptr x, int p, mpfr_rnd_t r) {
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    if (!mpfr_zero_p(x)) {
        if (x->_mpfr_exp > 4 * PRINT_LIMIT) unsupported("fixed output exponent");
        if (x->_mpfr_exp < -4 * p) {
            /* |x| < 2^exp and 10^p <= 2^(4p), so this is below half. */
            mpz_set_ui(n, away(x->_mpfr_sign, r));
        } else {
            long shift = unpack(n, x) + p;
            mpz_ui_pow_ui(d, 5, p);
            mpz_mul(n, n, d);
            if (shift >= 0) mpz_mul_2exp(n, n, shift);
            else {
                mpz_set_ui(d, 1);
                mpz_mul_2exp(d, d, -shift);
                quotient(n, d, mpfr_signbit(x), r, 0);
            }
        }
    }
    char *digits = malloc(mpz_sizeinbase(n, 10) + 2);
    if (!digits) abort();
    mpz_get_str(digits, 10, n);
    mpz_clears(n, d, NULL);
    return digits;
}

struct print_flags { int left, plus, space, zero, alt; };

static void print_fixed(struct print_buffer *buf, mpfr_srcptr x, int p, mpfr_rnd_t r,
                        int width, int upper, struct print_flags f) {
    char sign = mpfr_signbit(x) ? '-' : f.plus ? '+' : f.space ? ' ' : 0;
    char *digits = NULL;
    size_t n = 3;
    if (mpfr_number_p(x)) {
        digits = fixed_digits(x, p, r);
        n = strlen(digits);
    } else f.zero = 0;
    size_t count = digits && n <= (size_t)p ? (size_t)p + 1 : n;
    int point = digits && (p || f.alt);
    size_t len = count + point + (sign != 0);
    size_t gap = (size_t)width > len ? (size_t)width - len : 0;
    char *out = print_reserve(buf, len + gap);
    if (f.left) memset(out + len, ' ', gap);
    else if (!f.zero) {
        memset(out, ' ', gap);
        out += gap;
    }
    if (sign) *out++ = sign;
    if (f.zero && !f.left) {
        memset(out, '0', gap);
        out += gap;
    }
    if (!digits) {
        const char *word = mpfr_nan_p(x) ? (upper ? "NAN" : "nan") : (upper ? "INF" : "inf");
        memcpy(out, word, 3);
        return;
    }
    memset(out, '0', count - n);
    memcpy(out + count - n, digits, n);
    free(digits);
    if (point) {
        out += count - p;
        memmove(out + 1, out, p);
        *out = '.';
    }
}

/* A star consumes an int only after validating the conversion. */
static int print_field(const char **fmt) {
    if (**fmt == '*') {
        ++*fmt;
        return -1;
    }
    int n = 0;
    while (isdigit((unsigned char)**fmt)) {
        n = 10 * n + (**fmt - '0');
        ++*fmt;
        if (n > PRINT_LIMIT) unsupported("formatted field size");
    }
    return n;
}

int mpfr_vfprintf(FILE *file, const char *fmt, va_list args) {
    struct print_buffer buf = {0};
    va_list ap;
    va_copy(ap, args);
    while (*fmt) {
        if (*fmt != '%') {
            size_t n = strcspn(fmt, "%");
            memcpy(print_reserve(&buf, n), fmt, n);
            fmt += n;
            continue;
        }
        if (*++fmt == '%') {
            *print_reserve(&buf, 1) = '%';
            fmt++;
            continue;
        }
        struct print_flags f = {0};
        for (;; fmt++) {
            if (*fmt == '-') f.left = 1;
            else if (*fmt == '+') f.plus = 1;
            else if (*fmt == ' ') f.space = 1;
            else if (*fmt == '0') f.zero = 1;
            else if (*fmt == '#') f.alt = 1;
            else break;
        }
        int width = print_field(&fmt);
        int p = 6;
        if (*fmt == '.') {
            fmt++;
            p = print_field(&fmt);
        }
        if (*fmt != 'R') unsupported("formatted output type");
        fmt++;
        mpfr_rnd_t r = MPFR_RNDN;
        int dynamic = *fmt == '*';
        switch (*fmt) {
            case 'N': case '*': fmt++; break;
            case 'Z': r = MPFR_RNDZ; fmt++; break;
            case 'U': r = MPFR_RNDU; fmt++; break;
            case 'D': r = MPFR_RNDD; fmt++; break;
            case 'Y': r = MPFR_RNDA; fmt++; break;
        }
        if (*fmt != 'f' && *fmt != 'F') unsupported("formatted output conversion");
        int upper = *fmt++ == 'F';
        if (width < 0) width = va_arg(ap, int);
        if (width < -PRINT_LIMIT || width > PRINT_LIMIT) unsupported("formatted width");
        if (width < 0) {
            f.left = 1;
            width = -width;
        }
        if (p < 0) p = va_arg(ap, int);
        if (p < 0) p = 6;
        if (p > PRINT_LIMIT) unsupported("formatted precision");
        if (dynamic) {
            r = va_arg(ap, int);
            if ((unsigned)r > MPFR_RNDA) unsupported("formatted rounding mode");
        }
        mpfr_srcptr x = va_arg(ap, mpfr_ptr);
        print_fixed(&buf, x, p, r, width, upper, f);
    }
    va_end(ap);
    int written = (int)buf.used;
    if (buf.used && fwrite(buf.data, 1, buf.used, file) != buf.used) written = -1;
    free(buf.data);
    return written;
}

int mpfr_vprintf(const char *fmt, va_list ap) {
    return mpfr_vfprintf(stdout, fmt, ap);
}

int mpfr_fprintf(FILE *file, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int n = mpfr_vfprintf(file, fmt, ap);
    va_end(ap);
    return n;
}

int mpfr_printf(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int n = mpfr_vprintf(fmt, ap);
    va_end(ap);
    return n;
}
