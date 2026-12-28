//! Check the actual C entry points with and without the Decimal feature.
//! Keep this process single-threaded so only the measured calls are counted.

#[path = "../../../tools/noalloc/src/counter.rs"]
mod counter;

use std::hint::black_box;

use numkit_capi::{
    abi::{Error, Mode, NUMKIT_BID128_TEXT_SIZE, NUMKIT_SCALED128_TEXT_SIZE},
    bid::{
        numkit_bid32_add, numkit_bid32_div, numkit_bid32_parse, numkit_bid64_div, numkit_bid64_fma,
        numkit_bid64_parse_quantum, numkit_bid64_quantize_scale, numkit_bid128_format,
        numkit_bid128_mul, numkit_bid128_parse, numkit_bid128_sqrt,
    },
    elementary::{numkit_bid128_exp, numkit_bid128_sincos},
    rational::{Fraction256, numkit_rational256_div},
    scaled::{
        numkit_scaled128_add, numkit_scaled128_format, numkit_scaled128_mul_div_to,
        numkit_scaled128_new, numkit_scaled128_parse_exact,
    },
};

fn main() {
    let mode = black_box(Mode::HalfEven as i32);
    let input = black_box(b"1.25");
    let p = input.as_ptr().cast();
    let n = input.len();
    let mut word = [0; NUMKIT_BID128_TEXT_SIZE];
    let mut fixed = [0; NUMKIT_SCALED128_TEXT_SIZE];
    let before = counter::calls();
    // SAFETY: p points to all n bytes of input throughout these calls.
    let (a, b, c, d) = unsafe {
        (
            numkit_bid32_parse(p, n, mode),
            numkit_bid64_parse_quantum(p, n),
            numkit_bid128_parse(p, n, mode),
            numkit_scaled128_parse_exact(p, n),
        )
    };
    assert_eq!((a.flags, c.flags), (0, 0));
    assert_eq!((b.error, d.error), (Error::None, Error::None));
    let (a, b, c, d) = (a.value, b.value, c.value, d.value);
    let sum = numkit_bid32_add(a, a, mode);
    black_box(numkit_bid32_div(a, sum.value, mode));
    let product = numkit_bid64_fma(b, b, b, mode);
    black_box(numkit_bid64_div(b, product.value, mode));
    black_box(numkit_bid64_quantize_scale(product.value, 1, mode));
    let square = numkit_bid128_mul(c, c, mode);
    black_box(numkit_bid128_sqrt(square.value, mode));
    black_box(numkit_bid128_exp(c, mode));
    black_box(numkit_bid128_sincos(c, mode));
    let tiny = numkit_scaled128_new(1, i32::MAX);
    let huge = numkit_scaled128_new(1, i32::MIN);
    assert_eq!(numkit_scaled128_add(tiny, huge).error, Error::Inexact);
    black_box(numkit_scaled128_mul_div_to(d, d, d, 1, mode));
    // SAFETY: both arrays are exclusively writable for their full lengths.
    unsafe {
        black_box(numkit_bid128_format(c, word.as_mut_ptr(), word.len()));
        black_box(numkit_scaled128_format(d, fixed.as_mut_ptr(), fixed.len()));
    }
    let fraction = Fraction256 {
        numerator: [1, 0, 0, 1234],
        denominator: [7, 0, 0, 5678],
    };
    let quotient = numkit_rational256_div(black_box(fraction), fraction);
    assert_eq!(quotient.error, Error::None);
    assert_eq!(quotient.value.numerator, [1, 0, 0, 0]);
    black_box((word, fixed));
    assert_eq!(counter::calls(), before, "bounded calls allocated");

    #[cfg(feature = "decimal")]
    {
        use numkit_capi::decimal::{numkit_decimal_free, numkit_decimal_parse};

        // SAFETY: input is still live. Release the newly owned handle once.
        unsafe {
            let handle = numkit_decimal_parse(p, n).value;
            numkit_decimal_free(black_box(handle));
        }
        assert!(
            counter::calls() > before,
            "counter missed handle allocation"
        );
    }
}
