//! Exact bounded reductions and single rounding at the decimal destination.
use numkit::{
    BoundedRationalSum as Sum, ConversionError, Fixed64, Fixed256, Rational32, Rational64,
    Rational128, Rational256, Rounding, Status,
};

type Test = Result<(), ConversionError>;

#[test]
fn mixed_terms_permutations_and_partitions() -> Test {
    let items = [
        Rational32::new(1, 3)?,
        Rational32::new(-2, 5)?,
        Rational32::new(7, 13)?,
    ];
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut s = Sum::new();
        let mut t = Sum::default();
        s.push(items[order[0]])?;
        t.push(Rational64::from(items[order[1]]))?;
        t.add_product(Rational128::from(items[order[2]]), Rational32::ONE)?;
        s.merge(&t)?;
        assert_eq!(s.value()?, Rational256::from(Rational32::new(92, 195)?));
        let (x, status) = Fixed64::<2>::from_rational_sum_round(&s, Rounding::HalfEven)?;
        assert_eq!(x, Fixed64::from_raw(47));
        assert!(status.contains(Status::INEXACT));
        assert_eq!(s.value()?, Rational256::from(Rational32::new(92, 195)?));
    }
    Ok(())
}

#[test]
fn full_product_and_atomic_failure() -> Test {
    let min = Rational256::from_integer(Fixed256::MIN);
    let max = Rational256::from_integer(Fixed256::MAX);
    let mut s = Sum::new();
    s.add_product(min, min)?;
    assert_eq!(s.value(), Err(ConversionError::Range));
    let saved = s;
    assert_eq!(s.merge(&saved), Err(ConversionError::Range));
    assert_eq!(s, saved);
    assert_eq!(s.add_product(min, min), Err(ConversionError::Range));
    assert_eq!(s, saved);
    s.add_product(min, max)?;
    s.push(min)?;
    assert_eq!(s.value()?, Rational256::ZERO);
    let tiny = Rational256::new(Fixed256::from_i128(1), [u64::MAX; 4])?;
    let other = Rational256::new(
        Fixed256::from_i128(1),
        [u64::MAX - 2, u64::MAX, u64::MAX, u64::MAX],
    )?;
    s.add_product(tiny, tiny)?;
    let saved = s;
    assert_eq!(s.value(), Err(ConversionError::Range));
    assert_eq!(s.push(other), Err(ConversionError::Range));
    assert_eq!(saved, s);
    s.add_product(tiny, Rational256::ZERO.checked_sub(tiny)?)?;
    assert_eq!(s, Sum::new());
    Ok(())
}

#[test]
fn receiver_limits_and_clear() -> Test {
    for (n, d) in [(0, 1), (512, 1), (1, 0), (1, 513)] {
        assert_eq!(Sum::with_limits(n, d), Err(ConversionError::Range));
    }
    let mut small = Sum::with_limits(1, 2)?;
    small.push(Rational32::new(-1, 2)?)?;
    let mut wide = Sum::new();
    wide.push(Rational64::new(3, 2)?)?;
    // The incoming numerator is too large alone but cancels to one.
    small.merge(&wide)?;
    assert_eq!(small.value()?, Rational256::ONE);
    let saved = small;
    assert_eq!(small.merge(&wide), Err(ConversionError::Range));
    assert_eq!(small, saved);
    small.clear();
    assert_eq!(small, Sum::with_limits(1, 2)?);
    assert_eq!(
        small.push(Rational32::new(1, 4)?),
        Err(ConversionError::Range)
    );
    assert_eq!(small.value()?, Rational256::ZERO);
    Ok(())
}

#[cfg(all(feature = "apr", feature = "apd"))]
#[test]
fn every_format_and_mode() -> Test {
    use numkit::{
        Compact64, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed96, Fixed128,
        Numeric, Rational, Scaled96, Scaled128, Scaled256, d32, d64, d96, d128, d256,
    };
    let min = Rational256::from_integer(Fixed256::MIN);
    let max = Rational256::from_integer(Fixed256::MAX);
    let tiny = Rational256::new(Fixed256::from_i128(1), [u64::MAX; 4])?;
    // Leave room for the odd factors of the cent midpoint denominator.
    let delta = Rational256::new(Fixed256::from_i128(1), [0, 0, 0, 1 << 48])?;
    let near = Rational256::new(Fixed256::MAX, [u64::MAX; 4])?;
    let from = |n, d| Rational32::new(n, d).map(Rational256::from);
    let one = Rational256::ONE;
    let zero = Rational256::ZERO;
    for (a, b, c) in [
        (min, min, zero),
        (min, max, zero),
        (tiny, tiny, zero),
        (near, tiny, zero),
        (near, near, zero),
        (tiny, Rational256::ZERO.checked_sub(tiny)?, zero),
        (delta, delta, from(201, 200)?),
        (
            delta,
            Rational256::ZERO.checked_sub(delta)?,
            from(201, 200)?,
        ),
        (from(1, 3)?, from(3, 4)?, zero),
        (from(-1, 6)?, from(1, 7)?, from(1, 42)?),
        (one, from(1, 3)?, zero),
        (from(10000, 1)?, one, zero),
        (min, one, zero),
    ] {
        let mut total = Sum::new();
        total.add_product(a, b)?;
        total.push(c)?;
        let exact = Rational::from(a) * Rational::from(b) + Rational::from(c);
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::Up,
            Rounding::Down,
            Rounding::ZeroFiveUp,
        ] {
            macro_rules! check {
                ($($ty:ty),+) => {$({
                    let actual=<$ty>::from_rational_sum_round(&total,mode);
                    let expected=<$ty>::from_big_rational_round(&exact,mode);
                    assert_eq!(actual,expected,"{} {mode:?} {exact}",stringify!($ty));
                    assert_eq!(actual.map(|(x,_)|x.to_string()),expected.map(|(x,_)|x.to_string()));
                })+};
            }
            check!(d32,d64,d96,d128,d256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,
                Fixed32<2>,Fixed64<-2>,Fixed96<20>,Fixed128<0>,Fixed256<76>,Numeric<5,2>,
                Compact64,Scaled96,Scaled128,Scaled256,DotNetDecimal);
        }
    }
    Ok(())
}

#[test]
fn merge_full_width_cross_products() -> Test {
    let half = Rational256::new(Fixed256::MAX, [u64::MAX; 4])?;
    let mut s = Sum::new();
    s.add_product(half, half)?;
    let mut t = s;
    // Both denominators use 512 bits. Their product uses 1,024.
    s.merge(&t)?;
    let saved = s;
    // Three copies fit after cancellation of 3 against the denominator.
    // Four copies cannot cancel a factor of two.
    let mut triple = s;
    triple.merge(&t)?;
    // The exact triple is just below 0.75. Finalize without narrowing
    // the reduced denominator to a Rational256.
    assert_eq!(triple.value(), Err(ConversionError::Range));
    for (mode, cents) in [(Rounding::Floor, 74), (Rounding::Ceiling, 75)] {
        let (rounded, flags) = Fixed64::<2>::from_rational_sum_round(&triple, mode)?;
        assert_eq!(rounded, Fixed64::from_raw(cents));
        assert!(flags.contains(Status::INEXACT));
    }
    assert_eq!(s.merge(&saved), Err(ConversionError::Range));
    assert_eq!(s, saved);
    t.clear();
    t.add_product(half, Rational256::ZERO.checked_sub(half)?)?;
    triple.merge(&t)?;
    assert_eq!(triple, saved);
    s.merge(&t)?;
    s.merge(&t)?;
    assert_eq!(s, Sum::new());
    Ok(())
}
