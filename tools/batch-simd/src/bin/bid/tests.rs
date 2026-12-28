use super::{BatchError, Bid, Bid32, Bid64, ConversionError, check, finite, inputs, layout, view};

fn verify<T: Bid>() {
    let fill = T::narrow(73).unwrap();
    let lanes = 256 / T::BITS as usize;
    let mut src = vec![T::word(0); 146];
    let mut dst = vec![fill; 146];
    for n in 0..=129 {
        for shift in 0..lanes {
            let a = view(&mut src, n, shift);
            let out = view(&mut dst, n, (shift + 1) % lanes);
            inputs(a, 17, "compact");
            out.fill(fill);
            assert_eq!(check(a, out), None);
            if n > 0 {
                out.fill(fill);
                assert_eq!(check(&a[..n - 1], out), Some(BatchError::Length));
                assert_eq!(check(a, &mut out[..n - 1]), Some(BatchError::Length));
            }
        }
    }
    let layout = layout::<T>();
    let high = 1 << layout.low_bits;
    let mut a = [finite::<T>(true, 43, -2); 17];
    // Vary the sign mask on an otherwise eligible block. Include negative
    // zero and the largest unsteered magnitude.
    for signs in 0..1 << lanes {
        for (i, x) in a[..lanes].iter_mut().enumerate() {
            *x = finite((signs >> i) & 1 != 0, if i == 0 { 0 } else { high - 1 }, -2);
        }
        assert_eq!(check(&a, &mut [fill; 17]), None);
    }
    for negative in [false, true] {
        let top = if T::BITS == 32 { 90 } else { 369 };
        for e in -layout.bias..=top {
            for c in [0, 1, 10, high - 1, high, layout.limit - 1, layout.limit] {
                a[3] = finite(negative, c, e);
                let result = check(&a, &mut [fill; 17]);
                if c == 0 || c == layout.limit || e == -2 {
                    assert_eq!(result, None);
                }
            }
        }
        let sign = (negative as u64) << (T::BITS - 1);
        for i in 0..17 {
            // Opposite errors later in the column must not overwrite the
            // first failing row or change the reported error.
            a.fill(finite(false, 91, -2));
            if i + 1 < a.len() {
                a[i + 1] = finite(true, 3, -3);
            }
            for tag in [60, 61, 62, 63] {
                a[i] = T::word(sign | (tag << (T::BITS - 7)) | 77);
                let error = BatchError::Row {
                    index: i,
                    error: ConversionError::NonFinite,
                };
                assert_eq!(check(&a, &mut [fill; 17]), Some(error));
            }
            a[i] = finite(negative, 11, -3);
            let error = BatchError::Row {
                index: i,
                error: ConversionError::Inexact,
            };
            assert_eq!(check(&a, &mut [fill; 17]), Some(error));
            let last = (1u64 << (T::BITS - 1)) / 1000;
            a[i] = finite(negative, last + 1, 1);
            let error = BatchError::Row {
                index: i,
                error: ConversionError::Range,
            };
            assert_eq!(check(&a, &mut [fill; 17]), Some(error));
            if i + 1 < a.len() {
                a[i + 1] = finite(false, 0, -2);
            }
            a[i] = finite(negative, last, 1);
            assert_eq!(check(&a, &mut [fill; 17]), None);
        }
    }
    // Raw words exercise both encodings and payloads independently of finite().
    let mut state = 0x53b9_19fa_2c35_3a09u64;
    for i in 0..16384 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        a.fill(finite(true, 209, -2));
        a[i % 17] = T::word(state);
        let _ = check(&a, &mut [fill; 17]);
    }
}

#[test]
fn bid32() {
    verify::<Bid32>();
}

#[test]
fn bid64() {
    verify::<Bid64>();
}
