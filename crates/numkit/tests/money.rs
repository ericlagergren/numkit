//! Currency identity, quantization and conservation of tagged amounts.

use core::num::NonZeroUsize;

use numkit::{
    ConversionError, Fixed128, Rounding,
    money::{Money, MoneyError},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Currency {
    Dollar,
    Euro,
}

use Currency::{Dollar, Euro};

type Cents = Money<Currency, 2>;
const RANGE: MoneyError = MoneyError::Decimal(ConversionError::Range);
const INVALID: MoneyError = MoneyError::Decimal(ConversionError::Invalid);
const ZERO_WEIGHT: MoneyError = MoneyError::Decimal(ConversionError::DivisionByZero);

#[test]
fn currency_checks_precede_arithmetic() -> Result<(), MoneyError> {
    const CENT: Cents = Cents::new(Dollar, Fixed128::from_raw(1));
    let min = Cents::from_minor(Dollar, i128::MIN);
    let max = Cents::from_minor(Dollar, i128::MAX);
    let other = Cents::from_minor(Euro, 1);
    assert_ne!(CENT, other);
    assert_eq!(min.checked_add(max)?, Cents::from_minor(Dollar, -1));
    assert_eq!(CENT.checked_sub(CENT)?.amount(), Fixed128::ZERO);
    assert_eq!(max.checked_add(CENT), Err(RANGE));
    assert_eq!(min.checked_sub(CENT), Err(RANGE));
    let mismatch = Err(MoneyError::CurrencyMismatch);
    assert_eq!(max.checked_add(other), mismatch);
    assert_eq!(min.checked_sub(other), mismatch);
    assert_eq!(CENT.checked_add(Cents::from_minor(Euro, 0)), mismatch);
    assert_eq!(other.checked_sub(Cents::from_minor(Dollar, 0)), mismatch);
    Ok(())
}

#[test]
fn minor_unit_rounding_and_factor_rounding() -> Result<(), MoneyError> {
    // Expected counts for 1.005, −1.005, 1.015 and −1.015.
    let cases = [
        (Rounding::HalfEven, [100, -100, 102, -102]),
        (Rounding::HalfUp, [101, -101, 102, -102]),
        (Rounding::HalfDown, [100, -100, 101, -101]),
        (Rounding::HalfCeiling, [101, -100, 102, -101]),
        (Rounding::HalfFloor, [100, -101, 101, -102]),
        (Rounding::Down, [100, -100, 101, -101]),
        (Rounding::Up, [101, -101, 102, -102]),
        (Rounding::Ceiling, [101, -100, 102, -101]),
        (Rounding::Floor, [100, -101, 101, -102]),
        (Rounding::ZeroFiveUp, [101, -101, 101, -101]),
    ];
    for (mode, expected) in cases {
        for (raw, units) in [1005, -1005, 1015, -1015].into_iter().zip(expected) {
            let input = Fixed128::<3>::from_raw(raw);
            let result = Cents::from_minor(Euro, units);
            assert_eq!(Cents::from_fixed_rounded(Euro, input, mode)?, result);
            assert_eq!(
                Cents::from_minor(Euro, 100).checked_mul(input, mode)?,
                result
            );
            assert_eq!(
                Cents::from_fixed_exact(Euro, input),
                Err(MoneyError::Decimal(ConversionError::Inexact))
            );
        }
    }
    let half = Fixed128::<1>::from_raw(5);
    assert_eq!(
        Cents::new(Dollar, Fixed128::MAX).checked_mul(half, Rounding::HalfEven)?,
        Cents::from_minor(Dollar, 1 << 126)
    );
    assert_eq!(
        Cents::new(Dollar, Fixed128::MIN).checked_mul(Fixed128::<0>::from_raw(-1), Rounding::Down),
        Err(RANGE)
    );
    Ok(())
}

#[test]
fn markers_and_scale_limits() -> Result<(), MoneyError> {
    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    struct Token;
    type Lots = Money<Token, -2>;
    let lots = Lots::from_fixed_exact(Token, Fixed128::<0>::from_raw(300))?;
    assert_eq!(lots.minor_units(), 3);
    assert_eq!(
        Lots::from_fixed_rounded(Token, Fixed128::<0>::from_raw(250), Rounding::HalfEven)?,
        Lots::from_minor(Token, 2)
    );
    assert_eq!(
        Money::<_, 32767>::from_fixed_exact(Token, Fixed128::<-32768>::from_raw(1)),
        Err(RANGE)
    );
    assert_eq!(
        Money::<_, -32768>::from_fixed_rounded(Token, Fixed128::<32767>::MIN, Rounding::Floor)?,
        Money::from_minor(Token, -1)
    );
    assert_eq!(
        Cents::from_fixed_exact(Euro, Fixed128::<3>::from_raw(-1230))?,
        Cents::from_minor(Euro, -123)
    );
    Ok(())
}

#[test]
fn shares_and_refunds_preserve_the_tag_and_sum() -> Result<(), MoneyError> {
    let count = NonZeroUsize::MIN.saturating_add(2);
    for sign in [1_i128, -1] {
        let bill = Cents::from_minor(Dollar, sign * 1000);
        let mut out = [Cents::from_minor(Euro, 99); 3];
        bill.allocate_into(&[1_u32, 1, 1], &mut out)?;
        assert_eq!(
            out.map(Cents::minor_units),
            [334 * sign, 333 * sign, 333 * sign]
        );
        assert!(bill.allocate_evenly(count).eq(out));
        let [a, b, c] = out;
        assert_eq!(a.checked_add(b)?.checked_add(c)?, bill);
        bill.allocate_into(&[1_u32, 5, 0], &mut out)?;
        assert_eq!(out.map(Cents::minor_units), [167 * sign, 833 * sign, 0]);
        assert_eq!(out.map(Cents::currency), [Dollar; 3]);
    }
    let min = Cents::new(Euro, Fixed128::MIN);
    let mut out = [min; 3];
    min.allocate_into(&[0_u32, 0, 1], &mut out)?;
    assert_eq!(out.map(Cents::minor_units), [0, 0, i128::MIN]);
    Ok(())
}

#[test]
fn invalid_splits_leave_all_outputs_unchanged() {
    let bill = Cents::from_minor(Dollar, 1000);
    let before = [Cents::from_minor(Euro, 4); 2];
    let mut out = before;
    assert_eq!(bill.allocate_into(&[1_u8; 3], &mut out), Err(INVALID));
    assert_eq!(out, before);
    assert_eq!(bill.allocate_into(&[1_u8], &mut out), Err(INVALID));
    assert_eq!(out, before);
    assert_eq!(bill.allocate_into(&[0_u8; 2], &mut out), Err(ZERO_WEIGHT));
    assert_eq!(out, before);
    let negative = [Fixed128::<3>::MAX, Fixed128::from_raw(-1)];
    assert_eq!(bill.allocate_into(&negative, &mut out), Err(INVALID));
    assert_eq!(out, before);
    assert_eq!(bill.allocate_into::<u8>(&[], &mut []), Err(ZERO_WEIGHT));
}

#[cfg(feature = "alloc")]
#[test]
fn full_width_weights_against_sorted_remainders() -> Result<(), MoneyError> {
    use num_bigint::BigInt;

    let mut state = 0xa2c85547a29e2683_6cddfc812376dedb_u128;
    let mut random = || {
        state ^= state << 17;
        state ^= state >> 31;
        state ^= state << 8;
        state
    };
    for _ in 0..32 {
        let weights = [0, random(), random(), u128::MAX, u128::MAX, 1 << 127];
        let total = weights.iter().copied().map(BigInt::from).sum::<BigInt>();
        for raw in [i128::MIN, i128::MAX, random() as i128, 1, 0, -1] {
            let m = BigInt::from(raw.unsigned_abs());
            let mut shares = weights.map(|w| (&m * w) / &total);
            let mut order = [0, 1, 2, 3, 4, 5];
            order.sort_by_key(|&i| core::cmp::Reverse((&m * weights[i]) % &total));
            let extra = &m - shares.iter().sum::<BigInt>();
            for (rank, i) in order.into_iter().enumerate() {
                if BigInt::from(rank) < extra {
                    shares[i] += 1;
                }
            }
            let bill = Cents::from_minor(Euro, raw);
            let mut out = [Cents::from_minor(Dollar, 1); 6];
            bill.allocate_into(&weights, &mut out)?;
            assert_eq!(out.map(Cents::currency), [Euro; 6]);
            assert_eq!(out.map(Cents::minor_units).into_iter().sum::<i128>(), raw);
            assert_eq!(
                out.map(|x| BigInt::from(x.minor_units())),
                shares.map(|x| x * raw.signum())
            );
        }
    }
    Ok(())
}
