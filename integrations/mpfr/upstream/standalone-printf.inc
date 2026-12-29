/* C-locale numeric output. Buffer the complete result so an
 * unsupported field never leaves a partially formatted line. No part of
 * the caller's format string is passed to a native printf function. */
enum { PRINT_DEFAULT = -2, PRINT_STAR = -1, PRINT_LIMIT = 1000000 };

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

/* Round once to significant digits. For g, choose the layout from the
 * rounded exponent, including a carry into the next power of ten. */
static char *significant_digits(mpfr_srcptr x, int *p, mpfr_rnd_t r, int general,
                                int upper, int alt, char *suffix) {
    int count = general ? (*p ? *p : 1) : *p + 1;
    if (count > PRINT_LIMIT) unsupported("formatted precision");
    char *digits = malloc((size_t)count + 2);
    if (!digits) abort();
    mpfr_exp_t e;
    mpfr_flags_t saved = flags;
    mpfr_get_str(digits, &e, 10, count, x, r);
    flags = saved;
    if (*digits == '-') memmove(digits, digits + 1, (size_t)count + 1);
    /* mpfr_get_str places the point before all digits. Zero needs an
     * explicit one-digit integer part in either notation. */
    if (mpfr_zero_p(x)) e = 1;
    if (!general || e - 1 < -4 || e - 1 >= count) {
        snprintf(suffix, 32, "%c%+03ld", upper ? 'E' : 'e', (long)e - 1);
        e = 1;
    }
    *p = count - (int)e;
    if (general && !alt) {
        while (*p && count > 1 && digits[count - 1] == '0') {
            digits[--count] = '\0';
            --*p;
        }
    }
    return digits;
}

/* Display |x| = m * 2^shift * 2^e. Binary puts one bit before
 * the point. Hex aligns e to a nibble boundary except at explicit
 * precision zero, where MPFR takes all four leading bits. */
static char *radix_digits(mpfr_srcptr x, int *p, mpfr_rnd_t r, int hex,
                          int upper, char *suffix) {
    mpz_t m;
    mpz_init(m);
    long e = 0;
    int bits = hex ? 4 : 1;
    if (mpfr_zero_p(x)) {
        if (*p < 0) *p = 0;
    } else {
        e = x->_mpfr_exp - 1;
        if (hex) e -= *p == 0 ? 3 : (e % 4 + 4) % 4;
        /* Subtract the output exponent before shifting, even at emin
         * and emax. The difference depends only on significand size. */
        long shift = unpack(m, x) - e;
        if (*p < 0) {
            long needed = -shift - (long)mpz_scan1(m, 0);
            *p = needed > 0 ? (int)((needed + bits - 1) / bits) : 0;
        }
        shift += bits * *p;
        if (shift >= 0) mpz_mul_2exp(m, m, shift);
        else {
            mpz_t d;
            mpz_init_set_ui(d, 1);
            mpz_mul_2exp(d, d, -shift);
            quotient(m, d, mpfr_signbit(x), r, 0);
            mpz_clear(d);
            /* A carry across the radix point's leading digit starts
             * a new exponent. The last retained digit was odd, so
             * nearest also rounds a midpoint away at this boundary. */
            if (mpz_sizeinbase(m, 2) > (size_t)bits * (*p + 1)) {
                mpz_tdiv_q_2exp(m, m, bits);
                e += bits;
            }
        }
    }
    snprintf(suffix, 32, "%c%+ld", upper ? 'P' : 'p', e);
    int base = hex ? 16 : 2;
    char *digits = malloc(mpz_sizeinbase(m, base) + 2);
    if (!digits) abort();
    mpz_get_str(digits, upper ? -base : base, m);
    mpz_clear(m);
    return digits;
}

struct print_flags { int left, plus, space, zero, alt; };

static void print_number(struct print_buffer *buf, mpfr_srcptr x, int p, mpfr_rnd_t r,
                          int width, char conversion, struct print_flags f) {
    int upper = isupper((unsigned char)conversion);
    int kind = tolower((unsigned char)conversion);
    int hex = kind == 'a';
    char suffix[32] = "";
    char sign = mpfr_signbit(x) ? '-' : f.plus ? '+' : f.space ? ' ' : 0;
    char *digits = NULL;
    size_t n = 3;
    if (mpfr_number_p(x)) {
        if (hex || kind == 'b') digits = radix_digits(x, &p, r, hex, upper, suffix);
        else {
            if (p < 0) p = kind == 'e' ? (int)mpfr_get_str_ndigits(10, x->_mpfr_prec) - 1 : 6;
            digits = kind == 'f' ? fixed_digits(x, p, r)
                                 : significant_digits(x, &p, r, kind == 'g', upper, f.alt, suffix);
        }
        n = strlen(digits);
    } else f.zero = 0;
    size_t count = digits && n <= (size_t)p ? (size_t)p + 1 : n;
    int point = digits && (p || f.alt);
    size_t tail = strlen(suffix);
    size_t prefix = digits && hex ? 2 : 0;
    size_t len = count + point + (sign != 0) + prefix + tail;
    size_t gap = (size_t)width > len ? (size_t)width - len : 0;
    char *out = print_reserve(buf, len + gap);
    if (f.left) memset(out + len, ' ', gap);
    else if (!f.zero) {
        memset(out, ' ', gap);
        out += gap;
    }
    if (sign) *out++ = sign;
    if (prefix) {
        memcpy(out, upper ? "0X" : "0x", prefix);
        out += prefix;
    }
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
    if (tail) memcpy(out + count + point, suffix, tail);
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
        return PRINT_STAR;
    }
    int n = 0;
    while (isdigit((unsigned char)**fmt)) {
        n = 10 * n + (**fmt - '0');
        ++*fmt;
        if (n > PRINT_LIMIT) unsupported("formatted field size");
    }
    return n;
}

static struct print_buffer print_render(const char *fmt, va_list args) {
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
        int p = PRINT_DEFAULT;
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
        if (!*fmt || !strchr("fFeEgGaAb", *fmt)) unsupported("formatted output conversion");
        char conversion = *fmt++;
        if (width == PRINT_STAR) width = va_arg(ap, int);
        if (width < -PRINT_LIMIT || width > PRINT_LIMIT) unsupported("formatted width");
        if (width < 0) {
            f.left = 1;
            width = -width;
        }
        if (p == PRINT_STAR) p = va_arg(ap, int);
        if (p > PRINT_LIMIT) unsupported("formatted precision");
        if (dynamic) {
            r = va_arg(ap, int);
            if ((unsigned)r > MPFR_RNDA) unsupported("formatted rounding mode");
        }
        mpfr_srcptr x = va_arg(ap, mpfr_ptr);
        print_number(&buf, x, p, r, width, conversion, f);
    }
    va_end(ap);
    return buf;
}

int mpfr_vfprintf(FILE *file, const char *fmt, va_list args) {
    struct print_buffer buf = print_render(fmt, args);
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

/* The full length excludes the terminator and is at most PRINT_LIMIT.
 * An empty result can have a null backing pointer. */
static void print_copy(char *dst, size_t size, struct print_buffer buf) {
    if (!size) return;
    size_t n = buf.used < size ? buf.used : size - 1;
    if (n) memcpy(dst, buf.data, n);
    dst[n] = '\0';
}

int mpfr_vsnprintf(char *dst, size_t size, const char *fmt, va_list ap) {
    if (size && !dst) return -1;
    struct print_buffer buf = print_render(fmt, ap);
    print_copy(dst, size, buf);
    free(buf.data);
    return (int)buf.used;
}

int mpfr_snprintf(char *dst, size_t size, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int n = mpfr_vsnprintf(dst, size, fmt, ap);
    va_end(ap);
    return n;
}

int mpfr_vsprintf(char *dst, const char *fmt, va_list ap) {
    /* The caller supplies enough nonoverlapping storage. */
    return mpfr_vsnprintf(dst, SIZE_MAX, fmt, ap);
}

int mpfr_sprintf(char *dst, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int n = mpfr_vsprintf(dst, fmt, ap);
    va_end(ap);
    return n;
}

int mpfr_vasprintf(char **dst, const char *fmt, va_list ap) {
    if (!dst) return -1;
    struct print_buffer buf = print_render(fmt, ap);
    /* mpfr_free_str uses the GMP release hook with strlen(s) + 1.
     * Keep the internal libc buffer private even when it fits exactly. */
    void *(*allocate)(size_t);
    mp_get_memory_functions(&allocate, NULL, NULL);
    char *s = allocate(buf.used + 1);
    if (s) {
        print_copy(s, buf.used + 1, buf);
        *dst = s;
    }
    free(buf.data);
    return s ? (int)buf.used : -1;
}

int mpfr_asprintf(char **dst, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int n = mpfr_vasprintf(dst, fmt, ap);
    va_end(ap);
    return n;
}
