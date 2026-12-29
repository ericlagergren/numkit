/* Optional ABI declarations must match both the configured tests and the
 * compiler building the private adapter. The bit bridge uses native-order
 * IEEE binary128 and an integer with the same size and word order. */
#if defined(NUMKIT_MPFR_FLOAT128) && defined(__FLT128_IS_IEC_60559__) && \
    __FLT128_IS_IEC_60559__ && __FLT128_MANT_DIG__ == 113 && \
    __FLT128_MIN_EXP__ == -16381 && __FLT128_MAX_EXP__ == 16384 && \
    __FLT128_HAS_DENORM__ && __FLT128_HAS_INFINITY__ && \
    __SIZEOF_FLOAT128__ == 16 && __SIZEOF_INT128__ == 16 && \
    defined(__FLOAT_WORD_ORDER__) && __FLOAT_WORD_ORDER__ == __BYTE_ORDER__
#define MPFR_WANT_FLOAT128 1
#endif
