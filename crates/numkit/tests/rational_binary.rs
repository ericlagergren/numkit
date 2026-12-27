//! Directed binary rounding, including ties and exponent boundaries.

use core::cmp::Ordering::{self, Equal, Greater, Less};

use numkit::{
    ConversionError, Fixed256, Rational32, Rational64, Rational128, Rational256, Rounding,
};

#[test]
fn constant_rounding() {
    const A: (f32, Ordering) =
        Rational32::from_integer(16_777_217).to_f32_round(Rounding::HalfEven);
    const B: (f64, Ordering) =
        Rational64::from_integer(-9_007_199_254_740_993).to_f64_round(Rounding::HalfFloor);
    const C: (f32, Ordering) = Rational128::ZERO.to_f32_round(Rounding::Floor);
    const D: (f64, Ordering) = Rational256::ONE.to_f64_round(Rounding::Up);
    assert_eq!(A, (16_777_216.0, Less));
    assert_eq!(B, (-9_007_199_254_740_994.0, Less));
    assert_eq!((C.0.to_bits(), C.1), (0, Equal));
    assert_eq!(D, (1.0, Equal));
}

#[test]
fn bounded_subnormal_and_overflow() -> Result<(), ConversionError> {
    let tiny = Rational256::new(Fixed256::from_i128(-1), [0, 0, 1 << 22, 0])?;
    let (z, order) = tiny.to_f32_round(Rounding::HalfEven);
    assert_eq!((z.to_bits(), order), ((-0.0f32).to_bits(), Greater));
    let least = -f32::from_bits(1);
    for mode in [Rounding::HalfFloor, Rounding::Up, Rounding::ZeroFiveUp] {
        assert_eq!(tiny.to_f32_round(mode), (least, Less));
    }
    // The overflow midpoint is 2^128 − 2^103.
    let n = Fixed256::from_raw([0, u64::MAX << 39, 0, 0]);
    let tie = Rational256::new(n, [1, 0, 0, 0])?;
    for mode in [Rounding::HalfDown, Rounding::Floor, Rounding::ZeroFiveUp] {
        assert_eq!(tie.to_f32_round(mode), (f32::MAX, Less));
    }
    for mode in [Rounding::HalfEven, Rounding::HalfUp, Rounding::Ceiling] {
        assert_eq!(tie.to_f32_round(mode), (f32::INFINITY, Greater));
    }
    Ok(())
}

#[test]
fn direct_binary32() -> Result<(), ConversionError> {
    // The positive offset from the binary32 midpoint disappears in binary64.
    let x = Rational128::new((1 << 100) + (1 << 76) + 1, 1 << 100)?;
    assert_eq!(x.to_f64().value() as f32, 1.0);
    assert_eq!(
        x.to_f32_round(Rounding::HalfEven),
        (1.0f32.next_up(), Greater)
    );
    let tenth = Rational32::new(-1, 10)?;
    assert_eq!(tenth.to_f64_round(Rounding::Floor), (-0.1, Less));
    assert_eq!(
        tenth.to_f64_round(Rounding::Ceiling),
        ((-0.1f64).next_up(), Greater)
    );
    Ok(())
}

#[cfg(feature = "alloc")]
mod arbitrary {
    use numkit::{BigInt, BigUint, Rational};

    use super::{ConversionError, Equal, Greater, Less, Ordering, Rounding};

    // Construct inputs from adjacent exact endpoints. Offsets of 2^-81 of
    // the spacing force the result to depend on digits well past the guard.
    fn check_gap(
        lo: f64,
        hi: f64,
        odd: bool,
        overflow_power: usize,
        round: impl Fn(&Rational, Rounding) -> (f64, Ordering),
    ) -> Result<(), ConversionError> {
        let lower = Rational::from_f64(lo)?;
        let upper = if hi.is_infinite() {
            Rational::from_ratio(BigInt::from(1) << overflow_power, 1u8.into())?
        } else {
            Rational::from_f64(hi)?
        };
        let gap = &upper - &lower;
        for delta in [-1, 0, 1] {
            let fraction = Rational::new((1 << 80) + delta, 1 << 81)?;
            let x = &lower + &gap * fraction;
            for negative in [false, true] {
                let signed = if negative { -&x } else { x.clone() };
                let exact = if negative { -&lower } else { lower.clone() };
                for (mode, higher_magnitude) in [
                    (Rounding::Up, true),
                    (Rounding::Down, false),
                    (Rounding::Floor, negative),
                    (Rounding::Ceiling, !negative),
                    (Rounding::HalfEven, delta > 0 || (delta == 0 && odd)),
                    (Rounding::HalfUp, delta >= 0),
                    (Rounding::HalfDown, delta > 0),
                    (
                        Rounding::HalfCeiling,
                        delta > 0 || (delta == 0 && !negative),
                    ),
                    (Rounding::HalfFloor, delta > 0 || (delta == 0 && negative)),
                    (Rounding::ZeroFiveUp, !odd),
                ] {
                    let magnitude = if higher_magnitude { hi } else { lo };
                    let want = if negative { -magnitude } else { magnitude };
                    let (actual, order) = round(&signed, mode);
                    assert_eq!(actual.to_bits(), want.to_bits(), "{mode:?} for {signed}");
                    let comparison = if actual.is_infinite() {
                        if negative { Less } else { Greater }
                    } else {
                        Rational::from_f64(actual)?.cmp(&signed)
                    };
                    assert_eq!(order, comparison);
                    let (same, order) = round(&exact, mode);
                    let unchanged = if negative && lo != 0.0 { -lo } else { lo };
                    assert_eq!((same.to_bits(), order), (unchanged.to_bits(), Equal));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn neighbors_both_signs_all_modes() -> Result<(), ConversionError> {
        for lo in [
            0.0,
            f32::from_bits(1),
            f32::MIN_POSITIVE.next_down(),
            f32::MIN_POSITIVE,
            1.0f32.next_down(),
            1.0,
            1.0f32.next_up(),
            f32::MAX,
        ] {
            check_gap(
                lo.into(),
                lo.next_up().into(),
                lo.to_bits() & 1 != 0,
                128,
                |x, mode| {
                    let (v, order) = x.to_f32_round(mode);
                    (v.into(), order)
                },
            )?;
        }
        for lo in [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            1.0f64.next_down(),
            1.0,
            1.0f64.next_up(),
            f64::MAX,
        ] {
            check_gap(
                lo,
                lo.next_up(),
                lo.to_bits() & 1 != 0,
                1024,
                Rational::to_f64_round,
            )?;
        }
        Ok(())
    }

    #[test]
    fn remainder_of_large_nearly_equal_components() -> Result<(), ConversionError> {
        // Both components exceed f64::MAX. Changing the odd denominator by
        // two moves the quotient from just below the midpoint to just above.
        let power = BigUint::from(1u8) << 4096_usize;
        for (denominator, up) in [(&power + 1_u8, false), (&power - 1_u8, true)] {
            let x = Rational::from_ratio(
                BigInt::from(&denominator + (&power >> 53_usize)),
                denominator,
            )?;
            let expected = if up {
                (1.0f64.next_up(), Greater)
            } else {
                (1.0, Less)
            };
            assert_eq!(x.to_f64_round(Rounding::HalfEven), expected);
            assert_eq!(x.to_f64().value(), expected.0);
        }
        Ok(())
    }

    #[test]
    fn beyond_range() -> Result<(), ConversionError> {
        let power = BigUint::from(1u8) << 4096_usize;
        let huge = Rational::from_ratio(-BigInt::from(power.clone()), 1u8.into())?;
        let tiny = Rational::from_ratio(1.into(), power)?;
        for mode in [Rounding::Ceiling, Rounding::ZeroFiveUp] {
            assert_eq!(huge.to_f64_round(mode), (-f64::MAX, Greater));
            assert_eq!(tiny.to_f64_round(mode), (f64::from_bits(1), Greater));
            assert_eq!(huge.to_f32_round(mode), (-f32::MAX, Greater));
            assert_eq!(tiny.to_f32_round(mode), (f32::from_bits(1), Greater));
        }
        assert_eq!(
            huge.to_f64_round(Rounding::Floor),
            (f64::NEG_INFINITY, Less)
        );
        assert_eq!(tiny.to_f64_round(Rounding::Floor), (0.0, Less));
        Ok(())
    }
}
