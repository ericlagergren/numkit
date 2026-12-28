//! BID-to-fixed columns agree with the public scalar conversion at every scale tested.

use numkit::{Bid32, Bid64, ConversionError, DecimalConvert, Fixed32, Fixed64, batch::BatchError};

#[test]
fn constant_block_tail_and_failure() {
    const COLUMN: ([Fixed64<2>; 9], Result<(), BatchError>) = {
        let mut input = [Bid64::from_bits((396 << 53) | 123); 9];
        input[0] = input[0].with_sign(true);
        input[3] = Bid64::from_bits((1 << 63) | (396 << 53));
        input[8] = Bid64::ONE;
        let mut out = [Fixed64::ZERO; 9];
        let result = Bid64::batch_to_fixed_exact(&input, &mut out);
        (out, result)
    };
    assert_eq!(COLUMN.1, Ok(()));
    assert_eq!(
        COLUMN.0.map(Fixed64::raw),
        [-123, 123, 123, 0, 123, 123, 123, 123, 100]
    );

    const FAIL: ([Fixed32<2>; 8], Result<(), BatchError>) = {
        let mut input = [Bid32::ONE; 8];
        input[2] = Bid32::MIN_POSITIVE_SUBNORMAL;
        input[3] = Bid32::SNAN;
        let mut out = [Fixed32::from_raw(-7); 8];
        let result = Bid32::batch_to_fixed_exact(&input, &mut out);
        (out, result)
    };
    assert_eq!(
        FAIL.1,
        Err(BatchError::Row {
            index: 2,
            error: ConversionError::Inexact
        })
    );
    assert_eq!(FAIL.0.map(Fixed32::raw), [100, 100, -7, -7, -7, -7, -7, -7]);
}

macro_rules! suite {
    ($name:ident, $bid:ident, $fixed:ident, $word:ty, $bits:literal, $bias:literal, $top:literal) => {
        #[test]
        fn $name() {
            fn verify<const S: i16>(a: &[$bid]) {
                let mut expected = vec![$fixed::<S>::from_raw(-73); a.len()];
                let mut actual = expected.clone();
                let result = a.iter().enumerate().try_for_each(|(index, value)| {
                    expected[index] = $fixed::try_from_exact(value)
                        .map_err(|error| BatchError::Row { index, error })?;
                    Ok(())
                });
                assert_eq!(
                    $bid::batch_to_fixed_exact(a, &mut actual),
                    result,
                    "{S}: {a:?}"
                );
                assert_eq!(actual, expected, "{S}: {a:?}");
            }

            let head = ($bias - 2) << $bits;
            let sign = 1 << (<$word>::BITS - 1);
            let low = (1 << $bits) - 1;
            let value = $bid::from_bits(head | low);
            for n in 0..=65 {
                let mut a = vec![value; n];
                for (i, x) in a.iter_mut().enumerate() {
                    *x = x.with_sign(i % 2 == 0);
                }
                verify::<2>(&a);
                let sentinel = $fixed::<2>::from_raw(-44);
                let mut out = vec![sentinel; n + 1];
                assert_eq!(
                    $bid::batch_to_fixed_exact(&a, &mut out),
                    Err(BatchError::Length)
                );
                if n > 0 {
                    assert_eq!(
                        $bid::batch_to_fixed_exact(&a, &mut out[..n - 1]),
                        Err(BatchError::Length)
                    );
                }
                assert!(out.iter().all(|&v| v == sentinel));
                for i in 0..n {
                    let saved = a[i];
                    for error in [$bid::MAX, $bid::NAN, $bid::MIN_POSITIVE_SUBNORMAL] {
                        a[i] = error;
                        verify::<2>(&a);
                    }
                    a[i] = saved;
                }
            }

            // A steering prefix occupies the space above the finite range of
            // small exponents. Do not accept it even if bias - S would match.
            let first_steered: $word = ($top + 1) << $bits;
            let steered = $bid::from_bits(first_steered | 1);
            let redundant = $bid::from_bits(first_steered | ((1 << ($bits - 2)) - 1));
            assert!(!steered.is_zero());
            assert!(redundant.is_zero() && !redundant.is_canonical());
            for v in [steered, redundant, $bid::INFINITY, $bid::SNAN] {
                verify::<{ $bias - $top - 1 }>(&[v; 17]);
                verify::<{ $bias + 1 }>(&[v; 17]);
            }
            // Both ends of the legitimate quantum range can use compact blocks.
            let edge = $bid::from_bits(sign | low);
            verify::<$bias>(&[edge; 17]);
            verify::<{ $bias - $top }>(&[$bid::from_bits(($top << $bits) | low); 17]);

            let mut state = 0x9b40_22ba_5bb3_a598u64;
            for i in 0..2048 {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let mut a = [$bid::ZERO; 17];
                a[i % 17] = $bid::from_bits(state as $word);
                verify::<{ i16::MIN }>(&a);
                verify::<{ i16::MAX }>(&a);
                verify::<-3>(&a);
                verify::<2>(&a);
                verify::<0>(&a);
            }
        }
    };
}

suite!(decimal32, Bid32, Fixed32, u32, 23, 101, 191);
suite!(decimal64, Bid64, Fixed64, u64, 53, 398, 767);
