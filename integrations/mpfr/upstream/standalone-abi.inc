/* Private MPFR 4.2.1 entry points used by the upstream tests. The
 * standalone adapter has one implementation per arithmetic operation. */
_Noreturn void mpfr_abort_prec_max(void) { abort(); }

void *mpfr_allocate_func(size_t size) {
    void *(*allocate)(size_t);
    mp_get_memory_functions(&allocate, NULL, NULL);
    void *p = allocate(size);
    if (!p) abort();
    return p;
}

void *mpfr_reallocate_func(void *p, size_t old, size_t size) {
    void *(*resize)(void *, size_t, size_t);
    mp_get_memory_functions(NULL, &resize, NULL);
    p = resize(p, old, size);
    if (!p) abort();
    return p;
}

int mpfr_mp_memory_cleanup(void) {
    /* The standalone cache holds function pointers only. */
    mpfr_free_cache();
    mpfr_free_pool();
    return 0;
}

void mpfr_set_prec_raw(mpfr_ptr x, mpfr_prec_t p) {
    x->_mpfr_prec = p;
}

extern int mpfr_add1(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int mpfr_add1sp(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    return mpfr_add1(x, a, b, r);
}
int mpfr_sub1(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    __mpfr_struct rhs = *b;
    rhs._mpfr_sign = a->_mpfr_sign;
    return mpfr_sub(x, a, &rhs, r);
}
int mpfr_sub1sp(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    return mpfr_sub1(x, a, b, r);
}
int mpfr_exp_2(mpfr_ptr x, mpfr_srcptr a, mpfr_rnd_t r) {
    return mpfr_exp(x, a, r);
}
int mpfr_exp_3(mpfr_ptr x, mpfr_srcptr a, mpfr_rnd_t r) {
    return mpfr_exp(x, a, r);
}
int mpfr_sincos_fast(mpfr_ptr s, mpfr_ptr c, mpfr_srcptr a, mpfr_rnd_t r) {
    if (s && c) return mpfr_sin_cos(s, c, a, r);
    int t = s ? mpfr_sin(s, a, r) : mpfr_cos(c, a, r);
    return (s ? 1 : 4) * (t < 0 ? 2 : t);
}

/* Extract the bit lengths used for precision and cancellation counts. */
int __gmpfr_int_ceil_log2(unsigned long n) {
    return n <= 1 ? 0 : GMP_NUMB_BITS - __builtin_clzl(n - 1);
}
long __gmpfr_floor_log2(double v) {
    int e;
    frexp(v, &e);
    return e - 1;
}
long __gmpfr_ceil_log2(double v) {
    int e;
    double m = frexp(v, &e);
    return e - (fabs(m) == 0.5);
}

int mpfr_cmp2(mpfr_srcptr a, mpfr_srcptr b, mpfr_prec_t *cancel) {
    /* Compare magnitudes. Truncation preserves the exponent of their
     * difference, even at a power-of-two boundary. */
    int cmp = mpfr_cmpabs(a, b);
    if (cmp) {
        struct environment saved = widen();
        __mpfr_struct left = *a, right = *b;
        left._mpfr_sign = right._mpfr_sign = 1;
        align_pair(&left, &right, 1);
        mpfr_t diff;
        mpfr_init2(diff, 1);
        mpfr_sub(diff, &left, &right, MPFR_RNDZ);
        *cancel = -diff->_mpfr_exp;
        mpfr_clear(diff);
        restore(saved);
    }
    return cmp;
}

int mpfr_round_near_x(mpfr_ptr x, mpfr_srcptr a, unsigned long err, int dir, mpfr_rnd_t r) {
    /* Below both precisions the perturbation can only break a tie or
     * change a directed rounding. Otherwise request more precision. */
    if (err <= (unsigned long)a->_mpfr_prec || err <= (unsigned long)x->_mpfr_prec + 1)
        return 0;
    return near_value(x, a, dir ? a->_mpfr_sign : -a->_mpfr_sign, r);
}

int mpfr_can_round_raw(const mp_limb_t *m, mp_size_t n, int sign, mpfr_exp_t err,
                       mpfr_rnd_t from, mpfr_rnd_t to, mpfr_prec_t p) {
    __mpfr_struct x = {n * GMP_NUMB_BITS, sign, 0, (mp_limb_t *)m};
    return mpfr_can_round(&x, err, from, to, p);
}

int mpfr_round_p(mp_limb_t *m, mp_size_t n, mpfr_exp_t err, mpfr_prec_t p) {
    return mpfr_can_round_raw(m, n, 1, err, MPFR_RNDN, MPFR_RNDZ, p);
}

int mpfr_frexp(mpfr_exp_t *e, mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    __mpfr_struct a = *y;
    *e = normalized(&a);
    if (!mpfr_regular_p(y)) return mpfr_set(x, y, r);
    /* A faithful copy truncates, so its exponent cannot carry. */
    if (r == MPFR_RNDF) return scale_binary(x, &a, 0, r);
    /* Move the scale outside the rounded significand before range
     * checking. The significand can carry into the next binade. */
    struct environment saved = widen();
    int t = mpfr_set(x, &a, r);
    restore(saved);
    *e += x->_mpfr_exp;
    x->_mpfr_exp = 0;
    return mpfr_check_range(x, t, r);
}

int mpfr_get_f(mpf_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (!mpfr_number_p(y)) {
        flags |= MPFR_FLAGS_ERANGE;
        return mpfr_nan_p(y) ? 0 : -y->_mpfr_sign;
    }
    if (mpfr_zero_p(y)) {
        mpf_set_ui(x, 0);
        return 0;
    }
    /* GMP aligns its exponent to whole limbs. Account for the unused
     * high bits when rounding to the actual destination precision. */
    __mpfr_struct a = *y;
    long e = normalized(&a);
    long pad = -e & (GMP_NUMB_BITS - 1);
    mpfr_t rounded;
    mpfr_init2(rounded, (long)x->_mp_prec * GMP_NUMB_BITS - pad);
    struct environment saved = widen();
    int t = mpfr_set(rounded, &a, r);
    restore(saved);
    if (t) flags |= MPFR_FLAGS_INEXACT;
    mpz_t z;
    mpz_init(z);
    long shift = e + mpfr_get_z_2exp(z, rounded);
    mpf_set_z(x, z);
    if (shift < 0) mpf_div_2exp(x, x, 0UL - (unsigned long)shift);
    else mpf_mul_2exp(x, x, (unsigned long)shift);
    mpz_clear(z);
    mpfr_clear(rounded);
    return t;
}

/* The floor of a nonnegative root fits in a limb. Directed rounding
 * at limb precision preserves that floor, including on exact powers. */
static unsigned long integer_root(unsigned long n, unsigned long degree) {
    struct environment saved = widen();
    mpfr_t a;
    mpfr_init2(a, GMP_NUMB_BITS);
    mpfr_set_ui(a, n, MPFR_RNDN);
    mpfr_rootn_ui(a, a, degree, MPFR_RNDZ);
    unsigned long root = mpfr_get_ui(a, MPFR_RNDZ);
    mpfr_clear(a);
    restore(saved);
    return root;
}
unsigned long __gmpfr_isqrt(unsigned long n) { return integer_root(n, 2); }
unsigned long __gmpfr_cuberoot(unsigned long n) { return integer_root(n, 3); }

/* The nearest-away macro invokes an arbitrary MPFR operation at one
 * extra bit. Retain the original storage (which can be borrowed) and
 * exponent range across that call, including nested invocations. */
struct nearest_call {
    __mpfr_struct target;
    struct environment env;
    struct nearest_call *outer;
};
static _Thread_local struct nearest_call *nearest_top;

void mpfr_round_nearest_away_begin(mpfr_ptr x) {
    struct nearest_call *call = malloc(sizeof *call);
    if (!call) abort();
    call->outer = nearest_top;
    nearest_top = call;
    call->target = *x;
    call->env = widen();
    emin = -EXP_LIMIT;
    emax = EXP_LIMIT;
    mpfr_init2(x, call->target._mpfr_prec + 1);
    mpfr_set(x, &call->target, MPFR_RNDN);
    flags = call->env.status;
}

int mpfr_round_nearest_away_end(mpfr_ptr x, int t) {
    struct nearest_call *call = nearest_top;
    nearest_top = call->outer;
    __mpfr_struct tmp = *x;
    *x = call->target;
    /* If the extra bit is set, the prior ternary result locates the
     * exact value relative to this midpoint. Exact ties round outward. */
    int inward = t != 0 && (t > 0) == (tmp._mpfr_sign > 0);
    int final = mpfr_set(x, &tmp, inward ? MPFR_RNDZ : MPFR_RNDA);
    mpfr_clear(&tmp);
    emin = call->env.low;
    emax = call->env.high;
    free(call);
    if (!final) final = t;
    /* Apply the caller's exponent bounds only after the significand
     * rounds. An exact half-minimum is the final outward tie. */
    if (!final && mpfr_regular_p(x) && x->_mpfr_exp == emin - 1 && mpfr_min_prec(x) == 1)
        return extreme(x, x->_mpfr_sign, 0, 1);
    return mpfr_check_range(x, final, MPFR_RNDN);
}
