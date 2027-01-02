//! Both terms are checked separately and against exact reconstruction.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
};

#[test]
fn const_pairs() -> Result<(), ConversionError> {
    const SUM: Result<(Bid32, Bid32), ConversionError> =
        Bid32::MAX.try_augmented_add(Bid32::MIN_POSITIVE_SUBNORMAL);
    const DIFF: Result<(Dpd64, Dpd64), ConversionError> = Dpd64::ONE.try_augmented_sub(Dpd64::ONE);
    const PRODUCT: Result<(Bid128, Bid128), ConversionError> =
        Bid128::EPSILON.try_augmented_mul(Bid128::EPSILON);
    assert_eq!(SUM?, (Bid32::MAX, Bid32::MIN_POSITIVE_SUBNORMAL));
    assert_eq!(DIFF?, (Dpd64::ZERO, Dpd64::ZERO));
    assert_eq!(PRODUCT?, (Bid128::EPSILON * Bid128::EPSILON, Bid128::ZERO));
    Ok(())
}

macro_rules! all_widths {
    ($check:ident) => {
        $check!(
            Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
        );
    };
}

#[test]
fn boundaries() {
    macro_rules! check {
        ($($ty:ident),+) => {$({
            let one = $ty::ONE;
            let half: $ty = "0.5".parse().unwrap();
            let odd: $ty = "9".repeat($ty::DIGITS).parse().unwrap();
            let floor: $ty = format!("4{}", "9".repeat($ty::DIGITS - 1)).parse().unwrap();
            // Ties toward zero can select an odd leading term.
            assert_eq!(odd.try_augmented_mul(half), Ok((floor, half)));
            assert_eq!((-odd).try_augmented_mul(half), Ok((-floor, -half)));
            assert_eq!(half.try_augmented_add(odd), Ok((odd, half)));
            assert_eq!((-odd).try_augmented_sub(half), Ok((-odd, -half)));
            let tiny = $ty::MIN_POSITIVE_SUBNORMAL;
            let max = $ty::MAX;
            assert_eq!(tiny.try_augmented_sub(max), Ok((-max, tiny)));
            assert_eq!(max.try_augmented_add(-tiny), Ok((max, -tiny)));
            assert_eq!(tiny.try_augmented_mul(one), Ok((tiny, $ty::ZERO)));
            assert_eq!(tiny.try_augmented_mul(half), Err(ConversionError::Inexact));
            assert_eq!(tiny.try_augmented_mul(one + half), Err(ConversionError::Inexact));
            assert_eq!(max.try_augmented_add(max), Err(ConversionError::Range));
            assert_eq!(max.try_augmented_mul(odd), Err(ConversionError::Range));
            assert_eq!(one.try_augmented_sub($ty::INFINITY), Err(ConversionError::NonFinite));
            assert_eq!($ty::SNAN.try_augmented_mul(one), Err(ConversionError::NonFinite));
            let (hi, lo) = (-$ty::ZERO).try_augmented_mul(one).unwrap();
            assert!(hi.is_sign_negative() && !lo.is_sign_negative());
            let (hi, lo) = one.try_augmented_sub(one).unwrap();
            assert!(hi.is_zero() && lo.is_zero() && !lo.is_sign_negative());
        })+};
    }
    all_widths!(check);
}

#[test]
fn carry_to_twice_a_power_of_ten() {
    // hi - a has one digit too many here, though the residual is short.
    macro_rules! check {
        ($($ty:ident),+) => {$({
            let below = |units: u32| -> $ty {
                format!("{}{}", "9".repeat($ty::DIGITS - 1), 10 - units).parse().unwrap()
            };
            let hi: $ty = format!("2e{}", $ty::DIGITS).parse().unwrap();
            // One unit of hi is ten units of a and b. A total deficit of
            // five is a tie and rounds toward zero instead.
            for (i, j) in [(1, 1), (1, 2), (2, 1), (1, 3), (2, 2), (3, 1)] {
                let (a, b) = (below(i), below(j));
                let deficit = $ty::try_from(i + j).unwrap();
                assert_eq!(a.try_augmented_add(b), Ok((hi, -deficit)));
                assert_eq!((-a).try_augmented_sub(b), Ok((-hi, deficit)));
            }
            let (lead, lo) = below(1).try_augmented_add(below(4)).unwrap();
            assert!(lead < hi && lo == $ty::try_from(5).unwrap());
        })+};
    }
    all_widths!(check);
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn rational_reconstruction() {
    use numkit::{Decimal, Rounding};

    macro_rules! check {
        ($($ty:ident),+) => {$({
            let ratio = |v: $ty| Decimal::from(v).to_rational().unwrap();
            let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
            let mut next = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                seed
            };
            for _ in 0..128 {
                let mut sample = || {
                    let mut digits = if next() & 1 == 0 { "-1" } else { "8" }.to_owned();
                    for _ in 1..$ty::DIGITS {
                        digits.push(char::from(b'0' + (next() % 10) as u8));
                    }
                    let power = (next() % 75) as i32 - 37;
                    format!("{digits}e{power}").parse::<$ty>().unwrap()
                };
                let (a, b) = (sample(), sample());
                let (x,y) = (ratio(a), ratio(b));
                let mode = Rounding::HalfDown;
                for (pair, lead, exact) in [
                    (a.try_augmented_add(b), a.const_add_round(b, mode).0, &x + &y),
                    (a.try_augmented_sub(b), a.const_sub_round(b, mode).0, &x - &y),
                    (a.try_augmented_mul(b), a.const_mul_round(b, mode).0, &x * &y),
                ] {
                    let (hi, lo) = pair.unwrap();
                    assert_eq!(hi, lead);
                    assert_eq!(ratio(hi) + ratio(lo), exact);
                }
            }
        })+};
    }
    all_widths!(check);
}
