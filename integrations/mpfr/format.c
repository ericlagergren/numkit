/* GNU awk's integer and floating-point format strings in the C locale. */
#include "mpfr.h"
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

static char digit(const char *s, int n, int i) { return i >= 0 && i < n ? s[i] : '0'; }

/* Return unsigned digits with punctuation and exponent. Round the exact
 * dyadic value in decimal before choosing fixed or scientific notation. */
static char *render(mpfr_srcptr x, int mode, int p, char conversion, int alt) {
    int kind = tolower((unsigned char)conversion);
    if (kind != 'f' && kind != 'e' && kind != 'g')
        return NULL;
    if (p < 0 || p > MPFR_PREC_MAX)
        return NULL;
    if (kind == 'g' && !p)
        p = 1;
    numkit_decimal_result r;
    if (kind == 'f') {
        char unit[32];
        int len = snprintf(unit, sizeof unit, "1E-%d", p);
        numkit_decimal *q = numkit_decimal_parse(unit, (size_t)len).value;
        r = numkit_decimal_quantize(x->value, q, NUMKIT_MAX_PRECISION, mode);
        numkit_decimal_free(q);
    } else {
        r = numkit_decimal_round(x->value, (uint32_t)(p + (kind == 'e')), mode);
    }
    size_t size = numkit_decimal_format(r.value, NULL, 0) + 1;
    char *text = malloc(size);
    if (!text)
        abort();
    numkit_decimal_format(r.value, text, size);
    numkit_decimal_free(r.value);
    char *digits = text + (*text == '-');
    if (!isdigit((unsigned char)*digits)) {
        memmove(text, digits, strlen(digits) + 1);
        return text;
    }
    char *e = strchr(digits, 'E');
    int exp = e ? atoi(e + 1) : 0;
    if (e)
        *e = 0;
    char *dot = strchr(digits, '.');
    if (dot) {
        int places = (int)strlen(dot + 1);
        exp -= places;
        memmove(dot, dot + 1, (size_t)places + 1);
    }
    while (*digits == '0' && digits[1])
        digits++;
    int n = (int)strlen(digits);
    exp = *digits == '0' ? 0 : exp + n - 1;
    int scientific = kind == 'e' || (kind == 'g' && (exp < -4 || exp >= p));
    int point = scientific ? 1 : exp + 1;
    int fraction = kind == 'g' ? p - point : p;
    char *s = malloc((size_t)(abs(point) + fraction + 40));
    if (!s)
        abort();
    char *end = s;
    if (point <= 0)
        *end++ = '0';
    for (int i = 0; i < point; i++)
        *end++ = digit(digits, n, i);
    if (fraction || alt)
        *end++ = '.';
    for (int i = 0; i < fraction; i++)
        *end++ = digit(digits, n, point + i);
    if (kind == 'g' && !alt && fraction) {
        while (end[-1] == '0')
            end--;
        if (end[-1] == '.')
            end--;
    }
    if (scientific)
        end += sprintf(end, "%c%+03d", isupper((unsigned char)conversion) ? 'E' : 'e', exp);
    *end = 0;
    free(text);
    return s;
}

int mpfr_snprintf(char *buf, size_t size, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    if (!strchr(fmt, 'R')) {
        int n = gmp_vsnprintf(buf, size, fmt, ap);
        va_end(ap);
        return n;
    }
    int width = va_arg(ap, int);
    int p = va_arg(ap, int);
    int mode = va_arg(ap, int);
    mpfr_ptr x = va_arg(ap, mpfr_ptr);
    va_end(ap);
    char *s = render(x, mode, p, fmt[strlen(fmt) - 1], strchr(fmt, '#') != NULL);
    if (!s) {
        if (size)
            *buf = 0;
        return -1;
    }
    const char *sign = mpfr_signbit(x) ? "-" : strchr(fmt, '+') ? "+" : strchr(fmt, ' ') ? " " : "";
    int pad = width - (int)strlen(sign) - (int)strlen(s);
    if (pad < 0)
        pad = 0;
    int n;
    if (strchr(fmt, '-'))
        n = snprintf(buf, size, "%s%s%*s", sign, s, pad, "");
    else if (strchr(fmt, '0') && pad)
        n = snprintf(buf, size, "%s%0*d%s", sign, pad, 0, s);
    else
        n = snprintf(buf, size, "%*s%s%s", pad, "", sign, s);
    free(s);
    return n;
}

/* Profiling and diagnostic strings have a single %Rg or %R*g. */
int mpfr_vasprintf(char **out, const char *fmt, va_list args) {
    const char *spec = strchr(fmt, 'R');
    if (!spec)
        return gmp_vasprintf(out, fmt, args);
    const char *r = spec;
    while (r > fmt && *r != '%')
        r--;
    if (*r != '%')
        return -1;
    const char *name = NULL;
    int arg = 0;
    static const char prefix[] = "%s: argument #%d ";
    const char *body = fmt;
    if (!strncmp(fmt, prefix, sizeof(prefix) - 1)) {
        body += sizeof(prefix) - 1;
        name = va_arg(args, const char *);
        arg = va_arg(args, int);
    }
    int precision = !strncmp(fmt, "%.*R", 4)    ? va_arg(args, int)
                    : !strncmp(fmt, "%.17R", 5) ? 17
                                                : 6;
    int mode = spec[1] == '*' ? va_arg(args, int) : mpfr_get_default_rounding_mode();
    mpfr_ptr x = va_arg(args, mpfr_ptr);
    char *s = render(x, mode, precision, 'g', 0);
    if (!s)
        return -1;
    const char *sign = mpfr_signbit(x) ? "-" : "";
    const char *suffix = spec + (spec[1] == '*' ? 3 : 2);
    int n;
    if (name)
        n = gmp_asprintf(out, "%s: argument #%d %.*s%s%s%s", name, arg, (int)(r - body), body, sign,
                         s, suffix);
    else
        n = gmp_asprintf(out, "%.*s%s%s%s", (int)(r - fmt), fmt, sign, s, suffix);
    free(s);
    return n;
}

/* The configure link check uses this one format. */
int mpfr_printf(const char *fmt, ...) {
    if (strcmp(fmt, "%Rf%Zd"))
        return -1;
    va_list ap;
    va_start(ap, fmt);
    mpfr_ptr x = va_arg(ap, mpfr_ptr);
    mpz_ptr z = va_arg(ap, mpz_ptr);
    va_end(ap);
    char *s = render(x, MPFR_RNDN, 6, 'f', 0);
    if (!s)
        return -1;
    int n = gmp_printf("%s%s%Zd", mpfr_signbit(x) ? "-" : "", s, z);
    free(s);
    return n;
}
