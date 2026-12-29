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

/* This bridge decodes BID, never DPD. Keep the two C decimal widths
 * together because MPFR reports a single decimal capability. */
#if defined(NUMKIT_MPFR_DECIMAL) && __DECIMAL_BID_FORMAT__ && \
    __DEC64_MANT_DIG__ == 16 && __DEC64_MIN_EXP__ == -382 && __DEC64_MAX_EXP__ == 385 && \
    __DEC128_MANT_DIG__ == 34 && __DEC128_MIN_EXP__ == -6142 && __DEC128_MAX_EXP__ == 6145 && \
    __SIZEOF_INT128__ == 16 && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
#define MPFR_WANT_DECIMAL_FLOATS 1
#endif
