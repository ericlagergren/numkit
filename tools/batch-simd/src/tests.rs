use super::{BatchError, ConversionError, Fixed32, Fixed64, Word, check, inputs, view};

fn verify<T: Word, const SUB: bool>() {
    let word = |x| T::narrow(x).unwrap();
    let top = 1i128 << (T::BITS - 1);
    let values = [-top, -top + 1, -1, 0, 1, top - 2, top - 1];
    let lanes = 256 / T::BITS as usize;
    for n in 0..=129 {
        let (mut left, mut right, mut dest) = (
            vec![word(0); n + 16],
            vec![word(0); n + 16],
            vec![word(0); n + 16],
        );
        for shift in 0..lanes {
            let a = view(&mut left, n, shift);
            let b = view(&mut right, n, (shift + 1) % lanes);
            let out = view(&mut dest, n, (shift + 3) % lanes);
            inputs::<T, SUB>(a, b, n as u64 + 1, None);
            out.fill(word(42));
            assert_eq!(check::<T, SUB>(a, b, out), None);
            if n > 0 {
                out.fill(word(83));
                let error = Some(BatchError::Length);
                assert_eq!(check::<T, SUB>(&a[..n - 1], b, out), error);
                assert_eq!(check::<T, SUB>(a, &b[..n - 1], out), error);
                assert_eq!(check::<T, SUB>(a, b, &mut out[..n - 1]), error);
            }
        }
        // Two adjacent errors. Reverse the signs to exercise negative overflow first.
        for i in 0..n {
            let a = view(&mut left, n, 1);
            let b = view(&mut right, n, 2);
            let out = view(&mut dest, n, 3);
            inputs::<T, SUB>(a, b, 17, Some(i));
            out.fill(word(17));
            let error = Some(BatchError::Row {
                index: i,
                error: ConversionError::Range,
            });
            assert_eq!(check::<T, SUB>(a, b, out), error);
            a[i] = word(-top);
            b[i] = word(if SUB { 1 } else { -1 });
            out.fill(word(-17));
            assert_eq!(check::<T, SUB>(a, b, out), error);
        }
    }
    for x in values {
        for y in values {
            let mut a = [word(2); 79];
            let mut b = [word(-3); 79];
            for i in [0, 3, 4, 7, 8, 63, 64, 71, 72, 78] {
                a[i] = word(x);
                b[i] = word(y);
                let _ = check::<T, SUB>(&a, &b, &mut [word(31); 79]);
                a[i] = word(2);
                b[i] = word(-3);
            }
        }
    }
}

#[test]
fn fixed32() {
    verify::<Fixed32<2>, false>();
    verify::<Fixed32<2>, true>();
}

#[test]
fn fixed64() {
    verify::<Fixed64<2>, false>();
    verify::<Fixed64<2>, true>();
}
