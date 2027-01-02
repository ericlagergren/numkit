//! Minimal round-trip fractions under binary nearest-even rounding.

#[cfg(feature = "apr")]
use numkit::Rational;
#[cfg(all(feature = "apd", feature = "apr"))]
use numkit::{BigInt, BigUint, Decimal};
use numkit::{
    ConversionError::{self, NonFinite, Range},
    Rational32, Rational64, Rational128, Rational256,
};

#[test]
fn common_inputs() -> Result<(), ConversionError> {
    const TENTH: Result<Rational32, ConversionError> = Rational32::from_f64_simplest(0.1);
    const THIRD: Result<Rational64, ConversionError> = Rational64::from_f32_simplest(-1.0 / 3.0);
    assert_eq!(TENTH?, Rational32::new(1, 10)?);
    assert_eq!(THIRD?, Rational64::new(-1, 3)?);
    assert_eq!(Rational128::from_f32_simplest(-0.0)?, Rational128::ZERO);
    assert_eq!(Rational256::from_f64_simplest(0.0)?, Rational256::ZERO);
    for x in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
        assert_eq!(Rational32::from_f32_simplest(x), Err(NonFinite));
        assert_eq!(Rational256::from_f64_simplest(x.into()), Err(NonFinite));
        #[cfg(feature = "apr")]
        {
            assert_eq!(Rational::from_f32_simplest(x), Err(NonFinite));
            assert_eq!(Rational::from_f64_simplest(x.into()), Err(NonFinite));
        }
    }
    assert_eq!(
        Rational32::from_f64_simplest(1.0 / 4294967296.0),
        Err(Range)
    );
    assert_eq!(Rational256::from_f64_simplest(f64::MAX), Err(Range));
    assert_eq!(
        Rational256::from_f64_simplest(f64::from_bits(1)),
        Err(Range)
    );
    Ok(())
}

#[test]
fn integer_midpoints() -> Result<(), ConversionError> {
    // At a power of two the lower half-ulp is smaller than the upper.
    // The next value has odd significand and loses the tie at x+2.
    let x = 1i64 << 54;
    for (bits, expected) in [(0, x - 1), (1, x + 3), (2, x + 6)] {
        let v = f64::from_bits((x as f64).to_bits() + bits);
        assert_eq!(
            Rational64::from_f64_simplest(v)?,
            Rational64::from_integer(expected)
        );
        assert_eq!(
            Rational64::from_f64_simplest(-v)?,
            Rational64::from_integer(-expected)
        );
    }
    let x = 1i32 << 25;
    for (bits, expected) in [(0, x - 1), (1, x + 3), (2, x + 6)] {
        let v = f32::from_bits((x as f32).to_bits() + bits);
        assert_eq!(
            Rational32::from_f32_simplest(v)?,
            Rational32::from_integer(expected)
        );
        assert_eq!(
            Rational32::from_f32_simplest(-v)?,
            Rational32::from_integer(-expected)
        );
    }
    Ok(())
}

#[test]
fn exhaustive_small_denominators() -> Result<(), ConversionError> {
    for p in -20..=20 {
        for q in 1..=16 {
            let x = p as f32 / q as f32;
            let y = p as f64 / q as f64;
            let mut best32 = None;
            let mut best64 = None;
            for d in 1..=q {
                for n in -20..=20i32 {
                    let key = (d, n.abs(), n);
                    if n as f32 / d as f32 == x && best32.is_none_or(|old| key < old) {
                        best32 = Some(key);
                    }
                    if n as f64 / d as f64 == y && best64.is_none_or(|old| key < old) {
                        best64 = Some(key);
                    }
                }
            }
            let a = Rational32::from_f32_simplest(x)?;
            let b = Rational32::from_f64_simplest(y)?;
            let key = |x: Rational32| (x.denominator(), x.numerator().abs(), x.numerator());
            assert_eq!(Some(key(a)), best32);
            assert_eq!(Some(key(b)), best64);
        }
    }
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn extreme_values() -> Result<(), ConversionError> {
    let x = Rational::from_f64_simplest(0.1)?;
    assert_eq!(x, Rational::new(1, 10)?);
    assert_ne!(x, Decimal::from(0.1_f64).to_rational()?);
    // The interval for the smallest subnormal excludes the upper midpoint
    // 3/2^k. Its simplest member is the first 1/d strictly below that bound.
    for (k, value) in [
        (150usize, Rational::from_f32_simplest(f32::from_bits(1))?),
        (1075, Rational::from_f64_simplest(f64::from_bits(1))?),
    ] {
        let d = (BigUint::from(1u8) << k) / 3u8 + 1u8;
        assert_eq!(value, Rational::from_ratio(1.into(), d)?);
    }
    // MAX has odd significand. Its lower midpoint is an excluded integer.
    for (width, half_ulp, value) in [
        (128usize, 103usize, Rational::from_f32_simplest(f32::MAX)?),
        (1024, 970, Rational::from_f64_simplest(f64::MAX)?),
    ] {
        let n = (BigInt::from(1u8) << width) - (BigInt::from(3u8) << half_ulp) + 1u8;
        assert_eq!(value, Rational::from_ratio(n, 1u8.into())?);
    }
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn neighboring_floats() -> Result<(), ConversionError> {
    // Independently decode the target and both neighbors through Decimal.
    // Compare twice the result against the two sums to avoid rounding.
    fn check(
        x: f64,
        prev: f64,
        next: f64,
        y: &Rational,
        even: bool,
    ) -> Result<(), ConversionError> {
        let exact = Decimal::from(x).to_rational()?;
        let lo = Decimal::from(prev).to_rational()? + &exact;
        let hi = Decimal::from(next).to_rational()? + exact;
        let twice = y + y;
        if even {
            assert!(lo <= twice && twice <= hi, "{x:?} = {y}");
        } else {
            assert!(lo < twice && twice < hi, "{x:?} = {y}");
        }
        Ok(())
    }
    let mut seed = 123456789u64;
    let random = core::iter::from_fn(|| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        Some((f64::from_bits(seed), f32::from_bits(seed as u32)))
    });
    let edges = [
        (f64::MIN_POSITIVE, f32::MIN_POSITIVE),
        (f64::MIN_POSITIVE.next_down(), f32::MIN_POSITIVE.next_down()),
        (f64::MIN_POSITIVE.next_up(), f32::MIN_POSITIVE.next_up()),
    ];
    for (v, narrow) in edges.into_iter().chain(random.take(128)) {
        if v.next_up().is_finite() && v.next_down().is_finite() {
            let y = Rational::from_f64_simplest(v)?;
            check(v, v.next_down(), v.next_up(), &y, v.to_bits() & 1 == 0)?;
            assert_eq!(Rational256::from_f64_simplest(v), Rational256::try_from(y));
        }
        if narrow.next_up().is_finite() && narrow.next_down().is_finite() {
            let y = Rational::from_f32_simplest(narrow)?;
            check(
                narrow.into(),
                narrow.next_down().into(),
                narrow.next_up().into(),
                &y,
                narrow.to_bits() & 1 == 0,
            )?;
            assert_eq!(
                Rational256::from_f32_simplest(narrow),
                Rational256::try_from(y)
            );
        }
    }
    Ok(())
}
