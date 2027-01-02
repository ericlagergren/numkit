/* Private floating-point interchange for the 64-bit MPFR 4.2.1 tests.
 * The field encodings below come from stock export probes. */
enum {
    FPIF_PREC_BASE = 249, FPIF_SHORT_EXP = 47,
    FPIF_ZERO = 119, FPIF_INF = 120, FPIF_NAN = 121
};

static unsigned fpif_bytes(uint64_t value) {
    unsigned n = 1;
    while (value >>= 8) ++n;
    return n;
}

static int fpif_write(FILE *stream, uint64_t value, unsigned count) {
    for (unsigned i = 0; i < count; ++i) {
        if (fputc(value & 255, stream) == EOF) return -1;
        value >>= 8;
    }
    return 0;
}

static int fpif_read(FILE *stream, unsigned count, uint64_t *value) {
    uint64_t n = 0;
    for (unsigned i = 0; i < count; ++i) {
        int byte = fgetc(stream);
        if (byte == EOF) return -1;
        n |= (uint64_t)byte << (8 * i);
    }
    *value = n;
    return 0;
}

/* Complete eight-byte groups start at the least significant limb and
 * use little-endian order. A shorter initial group instead contains the
 * high bytes of the low limb, most significant byte first. */
static int fpif_significand(FILE *stream, mpfr_ptr x, int writing) {
    size_t bytes = (x->_mpfr_prec + 7) / 8;
    size_t partial = bytes % 8;
    size_t n = limbs(x->_mpfr_prec);
    mp_limb_t *d = x->_mpfr_d;
    if (partial) {
        if (!writing) d[0] = 0;
        for (unsigned i = 0; i < partial; ++i) {
            unsigned shift = 56 - 8 * i;
            if (writing) {
                if (fputc((d[0] >> shift) & 255, stream) == EOF) return -1;
            } else {
                int byte = fgetc(stream);
                if (byte == EOF) return -1;
                d[0] |= (mp_limb_t)byte << shift;
            }
        }
    }
    for (size_t i = partial != 0; i < n; ++i) {
        if (writing) {
            if (fpif_write(stream, d[i], 8)) return -1;
        } else {
            uint64_t word;
            if (fpif_read(stream, 8, &word)) return -1;
            d[i] = word;
        }
    }
    return 0;
}

int mpfr_fpif_export(FILE *stream, mpfr_ptr x) {
    if (!stream) return -1;
    long p = x->_mpfr_prec;
    if (p < FPIF_PREC_BASE) {
        if (fputc(p + 7, stream) == EOF) return -1;
    } else {
        uint64_t extra = p - FPIF_PREC_BASE;
        unsigned count = fpif_bytes(extra);
        if (fputc(count - 1, stream) == EOF || fpif_write(stream, extra, count)) return -1;
    }
    int sign = mpfr_signbit(x) ? 128 : 0;
    if (!mpfr_regular_p(x)) {
        int code = mpfr_zero_p(x) ? FPIF_ZERO : mpfr_inf_p(x) ? FPIF_INF : FPIF_NAN;
        return fputc(sign | code, stream) == EOF ? -1 : 0;
    }
    long e = x->_mpfr_exp;
    if (e >= -FPIF_SHORT_EXP && e <= FPIF_SHORT_EXP) {
        if (fputc(sign | (e + FPIF_SHORT_EXP), stream) == EOF) return -1;
    } else {
        /* Extended exponents store the distance from the nearer endpoint
         * with the exponent sign in the high bit of the last byte. */
        uint64_t delta = (e < 0 ? -e : e) - FPIF_SHORT_EXP;
        unsigned count = fpif_bytes(delta << 1);
        if (e < 0) delta |= UINT64_C(1) << (8 * count - 1);
        if (fputc(sign | (2 * FPIF_SHORT_EXP + count), stream) == EOF ||
            fpif_write(stream, delta, count)) return -1;
    }
    return fpif_significand(stream, x, 1);
}

int mpfr_fpif_import(mpfr_ptr x, FILE *stream) {
    /* Reject invalid or unsupported precisions before changing x or
     * allocating a significand. A truncated prefix has no precision. */
    if (!stream) return -1;
    int first = fgetc(stream);
    if (first == EOF) return -1;
    long p = first - 7;
    if (first < 8) {
        uint64_t extra;
        if (fpif_read(stream, first + 1, &extra) ||
            extra > ADAPTER_PREC_MAX - FPIF_PREC_BASE) return -1;
        p = FPIF_PREC_BASE + extra;
    }

    mpfr_set_prec(x, p);
    int tag = fgetc(stream);
    if (tag == EOF) goto invalid;
    x->_mpfr_sign = tag & 128 ? -1 : 1;
    int code = tag & 127;
    /* A stored NaN carries its own sign and raises no exception. */
    if (code == FPIF_ZERO) x->_mpfr_exp = __MPFR_EXP_ZERO;
    else if (code == FPIF_INF) x->_mpfr_exp = __MPFR_EXP_INF;
    else if (code == FPIF_NAN) x->_mpfr_exp = __MPFR_EXP_NAN;
    else {
        long e = code - FPIF_SHORT_EXP;
        if (code > 2 * FPIF_SHORT_EXP) {
            unsigned count = code - 2 * FPIF_SHORT_EXP;
            uint64_t raw;
            if (count > 8 || fpif_read(stream, count, &raw)) goto invalid;
            uint64_t sign = UINT64_C(1) << (8 * count - 1);
            uint64_t delta = raw & (sign - 1);
            if (delta > LONG_MAX - FPIF_SHORT_EXP) goto invalid;
            e = (long)delta + FPIF_SHORT_EXP;
            if (raw & sign) e = -e;
        }
        if (e < emin || e > emax || fpif_significand(stream, x, 0)) goto invalid;
        size_t n = limbs(p);
        unsigned pad = 64 * n - p;
        if (!(x->_mpfr_d[n - 1] >> 63) ||
            (x->_mpfr_d[0] & ((UINT64_C(1) << pad) - 1))) goto invalid;
        x->_mpfr_exp = e;
    }
    return 0;

invalid:
    mpfr_set_nan(x);
    return -1;
}
