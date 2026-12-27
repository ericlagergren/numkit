/* Private source adapter for selected MPFR consumers. Recompile the program and plugins.
 * This layout must never be exchanged with the real MPFR library. */
#ifndef NUMKIT_PRIVATE_MPFR_H
#define NUMKIT_PRIVATE_MPFR_H

#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <gmp.h>
#include "numkit.h"

/* Select gawk's modern rounding and integer operand paths. */
#define MPFR_VERSION_NUM(a, b, c) (((a) << 16) | ((b) << 8) | (c))
#define MPFR_VERSION_MAJOR 3
#define MPFR_VERSION_MINOR 1
#define MPFR_VERSION MPFR_VERSION_NUM(3, 1, 0)
#define MPFR_PREC_MIN 1L
#define MPFR_PREC_MAX 1000000L
#define MPFR_EMIN_DEFAULT (-1000000L)
#define MPFR_EMAX_DEFAULT 1000000L

typedef long mpfr_prec_t;
typedef long mpfr_exp_t;
typedef int mpfr_rnd_t;
#define MPFR_RNDN NUMKIT_ROUNDING_HALF_EVEN
#define MPFR_RNDZ NUMKIT_ROUNDING_DOWN
#define MPFR_RNDU NUMKIT_ROUNDING_CEILING
#define MPFR_RNDD NUMKIT_ROUNDING_FLOOR
#define MPFR_RNDA NUMKIT_ROUNDING_UP

typedef struct {
    int tag;
    numkit_decimal *value;
    mpfr_prec_t prec;
} nk_float;
typedef nk_float __mpfr_struct;
typedef nk_float mpfr_t[1];
typedef nk_float *mpfr_ptr;
typedef const nk_float *mpfr_srcptr;

#define mpfr_get_version() "numkit-adapter"
void mpfr_set_default_prec(long);
void mpfr_set_default_rounding_mode(int);
int mpfr_get_default_rounding_mode(void);
int mpfr_set_emin(long);
int mpfr_set_emax(long);
void mpfr_init2(mpfr_ptr, long);
void mpfr_init(mpfr_ptr);
void mpfr_clear(mpfr_ptr);
void mpfr_set_prec(mpfr_ptr, long);
long mpfr_get_prec(mpfr_srcptr);
int mpfr_check_range(mpfr_ptr, int, int);
int mpfr_subnormalize(mpfr_ptr, int, int);

int mpfr_set(mpfr_ptr, mpfr_srcptr, int);
int mpfr_setsign(mpfr_ptr, mpfr_srcptr, int, int);
int mpfr_set_z(mpfr_ptr, mpz_srcptr, int);
int mpfr_init_set(mpfr_ptr, mpfr_srcptr, int);
void mpfr_set_nanflag(void);
int mpfr_nanflag_p(void);
void mpfr_clear_nanflag(void);
void mpfr_set_nan(mpfr_ptr);
void mpfr_swap(mpfr_ptr, mpfr_ptr);
int mpfr_set_si(mpfr_ptr, long, int);
int mpfr_set_ui(mpfr_ptr, unsigned long, int);
int mpfr_set_q(mpfr_ptr, mpq_srcptr, int);
void mpfr_get_q(mpq_ptr, mpfr_srcptr);
int mpfr_set_d(mpfr_ptr, double, int);
int mpfr_strtofr(mpfr_ptr, const char *, char **, int, int);
int mpfr_get_z(mpz_ptr, mpfr_srcptr, int);
double mpfr_get_d(mpfr_srcptr, int);
long mpfr_get_si(mpfr_srcptr, int);
unsigned long mpfr_get_ui(mpfr_srcptr, int);
#define mpfr_get_uj mpfr_get_ui
int mpfr_fits_intmax_p(mpfr_srcptr, int);
int mpfr_integer_p(mpfr_srcptr);
int mpfr_zero_p(mpfr_srcptr);
int mpfr_nan_p(mpfr_srcptr);
int mpfr_inf_p(mpfr_srcptr);
int mpfr_number_p(mpfr_srcptr);
int mpfr_sgn(mpfr_srcptr);
int mpfr_signbit(mpfr_srcptr);
int mpfr_cmp(mpfr_srcptr, mpfr_srcptr);
int mpfr_cmp_z(mpfr_srcptr, mpz_srcptr);

int mpfr_add(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_sub(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_mul(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_div(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_pow(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_fmod(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_atan2(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, int);
int mpfr_add_z(mpfr_ptr, mpfr_srcptr, mpz_srcptr, int);
int mpfr_sub_z(mpfr_ptr, mpfr_srcptr, mpz_srcptr, int);
int mpfr_z_sub(mpfr_ptr, mpz_srcptr, mpfr_srcptr, int);
int mpfr_mul_z(mpfr_ptr, mpfr_srcptr, mpz_srcptr, int);
int mpfr_pow_z(mpfr_ptr, mpfr_srcptr, mpz_srcptr, int);
int mpfr_add_si(mpfr_ptr, mpfr_srcptr, long, int);
int mpfr_neg(mpfr_ptr, mpfr_srcptr, int);
int mpfr_sqrt(mpfr_ptr, mpfr_srcptr, int);
int mpfr_log(mpfr_ptr, mpfr_srcptr, int);
int mpfr_exp(mpfr_ptr, mpfr_srcptr, int);
int mpfr_sin(mpfr_ptr, mpfr_srcptr, int);
int mpfr_cos(mpfr_ptr, mpfr_srcptr, int);
int mpfr_urandomb(mpfr_ptr, gmp_randstate_t);

/* The formats used by gawk, not a general printf implementation. */
int mpfr_snprintf(char *, size_t, const char *, ...);
int mpfr_vasprintf(char **, const char *, va_list);
int mpfr_printf(const char *, ...);
#define mpfr_fprintf gmp_fprintf
#define mpfr_free_str free
#endif
