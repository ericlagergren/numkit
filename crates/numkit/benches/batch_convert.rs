//! Paired timings for exact BID conversion to fixed-point cents.

use std::{fmt::Debug, hint::black_box, time::Instant};

use numkit::{Bid32, Bid64, ConversionError, Convert, Fixed32, Fixed64, batch::BatchError};

type BatchConvert<T, U> = fn(&[T], &mut [U]) -> Result<(), BatchError>;

fn time<T, U>(f: BatchConvert<T, U>, a: &[T], out: &mut [U], calls: usize) -> u128 {
    let start = Instant::now();
    for _ in 0..calls {
        let _ = black_box(f(black_box(a), black_box(out)));
        black_box(&*out);
    }
    start.elapsed().as_nanos()
}

fn measure<T, U: Debug + Copy + Eq>(
    case: &str,
    seed: u64,
    a: &[T],
    sentinel: U,
    methods: [BatchConvert<T, U>; 3],
) {
    let n = a.len();
    let mut out = vec![sentinel; n];
    let mut expected = out.clone();
    let result = methods[0](a, &mut expected);
    let failure = match case {
        "first" => Some((0, ConversionError::NonFinite)),
        "middle" => Some((509, ConversionError::Inexact)),
        "last" => Some((n - 1, ConversionError::Range)),
        _ => None,
    };
    assert_eq!(
        result.err(),
        failure.map(|(index, error)| BatchError::Row { index, error })
    );
    for f in methods {
        out.fill(sentinel);
        assert_eq!(f(a, &mut out), result);
        assert_eq!(out, expected);
    }
    let visited = failure.map_or(n, |(i, _)| i + 1);
    let calls = (1usize << 17).div_ceil(visited).min(32768);
    for f in methods {
        time(f, a, &mut out, calls.div_ceil(8));
    }
    let mut samples = [[0; 3]; 24];
    for (trial, row) in samples.iter_mut().enumerate() {
        // Each permutation of the three methods occurs four times.
        for j in 0..3 {
            let i = (trial + if trial % 6 < 3 { j } else { 2 - j }) % 3;
            row[i] = time(methods[i], a, &mut out, calls);
        }
    }
    let bits = size_of::<T>() * 8;
    for (trial, [public, direct, batch]) in samples.into_iter().enumerate() {
        println!("{bits},{case},{n},{seed},{trial},{calls},{public},{direct},{batch}");
    }
}

macro_rules! compare {
    ($name:ident, $bid:ty, $fixed:ty, $word:ty, $shift:literal, $cents:literal) => {
        fn $name(seed: u64) -> Result<(), Box<dyn std::error::Error>> {
            type T = $bid;
            type U = $fixed;
            const SIGN: $word = 1 << (<$word>::BITS - 1);
            const LOW: $word = (1 << $shift) - 1;
            const HEAD: $word = $cents << $shift;

            // Compare both the general conversion and a scalar implementation
            // of the same unsteered cents specialization as the batch.
            fn rows<const DIRECT: bool>(a: &[T], out: &mut [U]) -> Result<(), BatchError> {
                if a.len() != out.len() {
                    return Err(BatchError::Length);
                }
                for (index, (x, dst)) in a.iter().zip(out).enumerate() {
                    let bits = x.to_bits();
                    if DIRECT && bits & !(SIGN | LOW) == HEAD {
                        let m = (bits & LOW) as i64;
                        *dst = U::from_raw(if bits & SIGN == 0 { m } else { -m } as _);
                    } else {
                        *dst = U::try_from_exact(x)
                            .map_err(|error| BatchError::Row { index, error })?;
                    }
                }
                Ok(())
            }
            let methods: [BatchConvert<T, U>; 3] =
                [rows::<false>, rows::<true>, T::batch_to_fixed_exact];
            let sentinel = U::from_raw(-17);
            let rates = include_str!("../examples/data/ecb-dec-2025.csv");
            let mut yen = Vec::new();
            for row in rates.lines().skip(1) {
                yen.push(T::parse_exact(row.split(',').nth(2).ok_or("missing JPY")?)?);
            }
            measure("jpy", seed, &yen, sentinel, methods);
            for (case, n) in [
                ("compact", 7),
                ("compact", 8),
                ("compact", 64),
                ("compact", 65),
                ("compact", 1024),
                ("compact", 65537),
                ("rare", 1024),
                ("mixed", 1024),
                ("steered", 1024),
                ("first", 1024),
                ("middle", 1024),
                ("last", 1025),
            ] {
                let mut state = seed;
                let mut a = Vec::with_capacity(n);
                for i in 0..n {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    let bits = state as $word & (SIGN | LOW);
                    a.push(match case {
                        "rare" if i % 127 == 0 => T::from_bits(bits | (($cents + 1) << $shift)),
                        "mixed" if i % 2 == 0 => T::from_bits(bits | (($cents + 1) << $shift)),
                        "steered" => T::from_bits(
                            (bits & SIGN)
                                | (3 << (<$word>::BITS - 3))
                                | (HEAD >> 2)
                                | (bits & 1023),
                        ),
                        "first" if i == 0 => T::SNAN,
                        "middle" if i == 509 => T::MIN_POSITIVE_SUBNORMAL,
                        "last" if i == n - 1 => T::MAX,
                        _ => T::from_bits(bits | HEAD),
                    });
                }
                measure(case, seed, &a, sentinel, methods);
            }
            Ok(())
        }
    };
}

compare!(decimal32, Bid32, Fixed32<2>, u32, 23, 99);
compare!(decimal64, Bid64, Fixed64<2>, u64, 53, 396);

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("bits,case,rows,seed,trial,calls,public_ns,direct_ns,batch_ns");
    for seed in [17, 919] {
        decimal32(seed)?;
        decimal64(seed)?;
    }
    Ok(())
}
