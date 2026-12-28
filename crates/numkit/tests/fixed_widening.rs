//! Widen fixed-point expressions without changing the quantum or rounding.

use numkit::{Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Scaled96, Scaled128, Scaled256};

#[test]
fn sums_and_differences_are_exact() {
    const A: Fixed64<2> = Fixed32::<2>::MIN.widening_add(Fixed32::MIN);
    const B: Fixed96<-4> = Fixed64::<-4>::MAX.widening_sub(Fixed64::MIN);
    const C: Fixed128<18> = Fixed96::<18>::MIN.widening_sub(Fixed96::MAX);
    const D: Fixed256<0> = Fixed128::<0>::MIN.widening_add(Fixed128::MIN);
    assert_eq!(A.raw(), -(1_i64 << 32));
    assert_eq!(B.raw(), i128::from(u64::MAX));
    assert_eq!(C.raw(), 1 - (1_i128 << 96));
    assert_eq!(D.raw(), [0, 0, u64::MAX, u64::MAX]);
    assert_eq!(
        Fixed32::<0>::MAX.widening_sub(Fixed32::MIN).raw(),
        i64::from(u32::MAX)
    );
    assert_eq!(
        Fixed64::<0>::MIN.widening_add(Fixed64::MIN).raw(),
        -(1_i128 << 64)
    );
    assert_eq!(
        Fixed96::<0>::MIN.widening_add(Fixed96::MIN).raw(),
        -(1_i128 << 96)
    );
    assert_eq!(
        Fixed128::<0>::MAX.widening_sub(Fixed128::MIN).raw(),
        [u64::MAX, u64::MAX, 0, 0]
    );
    assert_eq!(
        Fixed128::<0>::MAX.widening_add(Fixed128::MIN).raw(),
        [u64::MAX; 4]
    );
}

#[test]
fn exact_products_and_combined_scales() {
    const A: Scaled96 = Fixed32::<-32768>::MIN.widening_mul(Fixed32::<-32768>::MIN);
    const B: Scaled128 = Fixed64::<32767>::MIN.widening_mul(Fixed64::<32767>::MIN);
    const C: Scaled256 = Fixed96::<32767>::MIN.widening_mul(Fixed96::<-32768>::MIN);
    const D: Scaled256 = Fixed128::<-32768>::MIN.widening_mul(Fixed128::<-32768>::MIN);
    assert_eq!((A.raw(), A.scale()), (1_i128 << 62, -65536));
    assert_eq!((B.raw(), B.scale()), (1_i128 << 126, 65534));
    assert_eq!((C.raw(), C.scale()), ([0, 0, 1 << 62, 0], -1));
    assert_eq!((D.raw(), D.scale()), ([0, 0, 0, 1 << 62], -65536));
    let z = Fixed128::<32767>::MIN.widening_mul(Fixed128::<32767>::ZERO);
    assert_eq!((z.raw(), z.scale()), ([0; 4], 65534));
    let signed = Fixed128::<-3>::MIN.widening_mul(Fixed128::<7>::from_raw(1));
    assert_eq!(signed.raw(), [0, 1 << 63, u64::MAX, u64::MAX]);
    assert_eq!(signed.scale(), 4);
    let price = Fixed64::<2>::from_raw(-125);
    let quantity = Fixed64::<3>::from_raw(1500);
    assert_eq!(price.widening_mul(quantity).to_string(), "-1.87500");
}

#[test]
fn cancellation_before_narrowing() -> Result<(), numkit::ConversionError> {
    use numkit::DecimalConvert;
    let amount = Fixed128::<4>::MAX;
    let double = amount.widening_add(amount);
    assert_eq!(
        Fixed128::<4>::try_from_exact(&double),
        Err(numkit::ConversionError::Range)
    );
    let recovered = double.checked_sub(amount.widening_add(Fixed128::ZERO))?;
    assert_eq!(Fixed128::<4>::try_from_exact(&recovered)?, amount);
    let x = Fixed128::<0>::MIN;
    let positive = x.widening_mul(Fixed128::<0>::from_raw(-1));
    assert_eq!(
        Fixed128::<0>::try_from_exact(&positive),
        Err(numkit::ConversionError::Range)
    );
    assert_eq!(
        positive.checked_add(x.widening_mul(Fixed128::<0>::from_raw(1)))?,
        Scaled256::ZERO
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn signed_integer_reference() -> Result<(), numkit::ConversionError> {
    use num_bigint::BigInt;

    fn signed(words: [u64; 4]) -> BigInt {
        BigInt::from_signed_bytes_le(&words.map(u64::to_le_bytes).concat())
    }

    // Include both endpoints and their neighbors at every width. Exercise
    // mixed signs and carries across the 32, 64 and 128-bit boundaries.
    fn inputs(bits: u32) -> [i128; 17] {
        let min = i128::MIN >> (128 - bits);
        let max = i128::MAX >> (128 - bits);
        let mut state = 0x95c1044bc81cf8a3_22d578ea442fc62c_u128;
        let mut random = || {
            state ^= state << 17;
            state ^= state >> 31;
            state ^= state << 8;
            (state as i128) >> (128 - bits)
        };
        [
            min,
            min + 1,
            min + 2,
            min / 2,
            -1,
            0,
            1,
            max / 2,
            max - 2,
            max - 1,
            max,
            random(),
            random(),
            random(),
            random(),
            random(),
            random(),
        ]
    }

    macro_rules! check {
        ($bits:literal,$ctor:expr,$sum:expr,$product:expr) => {{
            for a in inputs($bits) {
                for b in inputs($bits) {
                    let x = ($ctor)(a)?;
                    let y = ($ctor)(b)?;
                    let (a, b) = (BigInt::from(a), BigInt::from(b));
                    assert_eq!(($sum)(x.widening_add(y).raw()), &a + &b);
                    assert_eq!(($sum)(x.widening_sub(y).raw()), &a - &b);
                    let z = x.widening_mul(y);
                    assert_eq!(z.scale(), -34);
                    assert_eq!(($product)(z.raw()), &a * &b);
                }
            }
        }};
    }
    macro_rules! new {
        ($t:ident) => {
            |n: i128| Ok::<_, numkit::ConversionError>($t::<-17>::from_raw(n as _))
        };
    }
    check!(32, new!(Fixed32), BigInt::from, BigInt::from);
    check!(64, new!(Fixed64), BigInt::from, BigInt::from);
    check!(96, Fixed96::<-17>::from_raw, BigInt::from, signed);
    check!(128, new!(Fixed128), signed, signed);
    Ok(())
}
