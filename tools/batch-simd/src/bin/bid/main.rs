//! Compare exact BID-to-cents conversions using a fixed, bounded corpus.
#![forbid(unsafe_code)]

use std::{hint::black_box, time::Instant};

use numkit::{Bid32, Bid64, ConversionError, batch::BatchError};

use crate::{
    convert::Bid,
    oracle::{check, finite, layout},
    sampling::view,
};

mod convert;
mod oracle;
#[path = "../../sampling.rs"]
mod sampling;
#[cfg(test)]
mod tests;

fn inputs<T: Bid>(a: &mut [T], mut seed: u64, case: &str) {
    let layout = layout::<T>();
    let high = 1 << layout.low_bits;
    for (i, value) in a.iter_mut().enumerate() {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        let negative = seed >> 63 != 0;
        let m = seed % high;
        *value = match case {
            "steered" => finite(negative, high + m % (layout.limit - high), -2),
            "redundant" => finite(negative, layout.limit + m % 1024, -2),
            "mixed" if i % 2 == 0 => finite(negative, m / 10 * 10, -3),
            "rare" if i % 127 == 0 => finite(negative, m, -1),
            "zeros" => finite(i % 2 == 0, 0, -2),
            _ => finite(negative, m, -2),
        };
    }
}

fn suite<T: Bid>(seed: u64) {
    for (case, n, shift, fail) in [
        ("compact", 1, 0, None),
        ("compact", 7, 0, None),
        ("compact", 8, 0, None),
        ("compact", 64, 0, None),
        ("compact", 65, 1, None),
        ("compact", 1024, 0, None),
        ("compact", 1024, 1, None),
        ("compact", 65537, 1, None),
        ("zeros", 1024, 1, None),
        ("steered", 1024, 1, None),
        ("redundant", 1024, 1, None),
        ("mixed", 1024, 1, None),
        ("rare", 1024, 1, None),
        ("snan", 1024, 1, Some((0, ConversionError::NonFinite))),
        ("inexact", 1024, 1, Some((509, ConversionError::Inexact))),
        ("overflow", 1025, 1, Some((1024, ConversionError::Range))),
    ] {
        let mut input = vec![T::word(0); n + 16];
        let mut output = vec![T::narrow(-17).unwrap(); n + 16];
        let a = view(&mut input, n, shift);
        let out = view(&mut output, n, 3 * shift);
        inputs(a, seed, case);
        let expected = fail.map(|(index, error)| {
            a[index] = match error {
                ConversionError::NonFinite => T::word(63 << (T::BITS - 7)),
                ConversionError::Inexact => finite(true, 1, -3),
                ConversionError::Range => finite(false, layout::<T>().limit - 1, 4),
                _ => unreachable!(),
            };
            BatchError::Row { index, error }
        });
        assert_eq!(check(a, out), expected);
        let fingerprint = a.iter().fold(0u64, |state, x| {
            state.rotate_left(11).wrapping_add(x.bits())
        });
        let count = (1usize << 16)
            .div_ceil(fail.map_or(n, |(i, _)| i + 1))
            .min(16384);
        let samples = sampling::trials(T::methods(), count, |f, calls| {
            let start = Instant::now();
            for _ in 0..calls {
                let _ = black_box(f(black_box(a), black_box(out)));
                black_box(&*out);
            }
            start.elapsed().as_nanos()
        });
        let failure = fail.map_or(String::new(), |(i, _)| i.to_string());
        print!(
            "{seed},{},{case},{n},{shift},{failure},{fingerprint:016x},{count}",
            T::BITS
        );
        sampling::write(samples);
    }
}

fn main() {
    sampling::header();
    for seed in [17, 919] {
        suite::<Bid32>(seed);
        suite::<Bid64>(seed);
    }
}
