//! Radian enclosures over quadrant crossings, narrow gaps and huge exponents.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalConvert, DecimalTrigRound, Dpd32,
    Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Interval, Rounding,
    Rounding::{Ceiling, Floor},
    Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

/// Locate every multiple of π/2 independently on a half-radian grid.
/// For |k| <= 5 the scaled approximation to kπ/2 is within two units
/// of its true value and no nonzero axis comes that close to a grid point.
fn axes(lo: i32, hi: i32) -> [bool; 4] {
    let mut hits = [false; 4];
    for k in -5i32..=5 {
        let axis = k * 1_570_796;
        if (lo * 500_000..=hi * 500_000).contains(&axis) {
            hits[k.rem_euclid(4) as usize] = true;
        }
    }
    hits
}

#[test]
fn all_half_radian_intervals() -> Test {
    type Op = fn(Bid32, Rounding) -> (Bid32, Status);
    let half = |n| Bid32::try_from_exact(&Fixed32::<1>::from_raw(5 * n));
    for lo in -15..=15 {
        for hi in lo..=15 {
            let (a, b) = (half(lo)?, half(hi)?);
            let x = Interval::new(a, b)?;
            let [east, north, west, south] = axes(lo, hi);
            for (result, op, peak, trough) in [
                (x.try_sin()?, Bid32::sin_round as Op, north, south),
                (x.try_cos()?, Bid32::cos_round as Op, east, west),
            ] {
                let (mut lower, mut upper) = (op(a, Floor).0, op(a, Ceiling).0);
                if op(b, Floor).0 < lower {
                    lower = op(b, Floor).0;
                }
                if op(b, Ceiling).0 > upper {
                    upper = op(b, Ceiling).0;
                }
                if peak {
                    upper = Bid32::ONE;
                }
                if trough {
                    lower = -Bid32::ONE;
                }
                assert_eq!(result.bounds(), (lower, upper), "{x}");
            }
            if north || south {
                assert_eq!(x.try_tan(), Err(ConversionError::Invalid), "{x}");
            } else {
                assert_eq!(
                    x.try_tan()?.bounds(),
                    (a.tan_round(Floor).0, b.tan_round(Ceiling).0),
                    "{x}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn adjacent_to_poles() -> Test {
    let left = Bid64::parse_exact("1.570796326794896")?;
    let right = left.next_up();
    for (a, b, c, d) in [
        (Bid64::ONE, left, right, Bid64::parse_exact("2")?),
        (Bid64::parse_exact("-2")?, -right, -left, -Bid64::ONE),
    ] {
        let crossing = Interval::new(b, c)?;
        assert_eq!(crossing.try_tan(), Err(ConversionError::Invalid));
        assert!(crossing.try_cos()?.contains_zero());
        assert!(crossing.try_sin()?.contains(if b < Bid64::ZERO {
            -Bid64::ONE
        } else {
            Bid64::ONE
        }));
        for (lo, hi) in [(a, b), (c, d)] {
            let y = Interval::new(lo, hi)?.try_tan()?;
            assert_eq!(y.bounds(), (lo.tan_round(Floor).0, hi.tan_round(Ceiling).0));
            assert!(!y.contains_zero());
        }
    }
    Ok(())
}

#[test]
fn zeros_and_subnormals() -> Test {
    let z = Dpd64::ZERO;
    let t = Dpd64::MIN_POSITIVE_SUBNORMAL;
    for arc in [Interval::new(-z, z)?, Interval::new(-t, -z)?] {
        for result in [arc.try_sin()?, arc.try_tan()?] {
            let (lo, hi) = result.bounds();
            assert!(lo.is_sign_negative());
            assert_eq!(hi, z);
            assert_eq!(hi.is_sign_negative(), arc.bounds().1.is_sign_negative());
        }
        assert_eq!(arc.try_cos()?.bounds().1, Dpd64::ONE);
    }
    for a in [t, -t, z, -z] {
        let arc = Interval::singleton(a)?;
        let (lo, hi) = arc.try_sin()?.bounds();
        assert_eq!(lo.to_bits(), a.sin_round(Floor).0.to_bits());
        assert_eq!(hi.to_bits(), a.sin_round(Ceiling).0.to_bits());
        assert_eq!(
            arc.try_cos()?.bounds(),
            (a.cos_round(Floor).0, a.cos_round(Ceiling).0)
        );
    }
    Ok(())
}

fn point<T: DecimalTrigRound>(x: T) -> Test {
    let arc = Interval::singleton(x)?;
    assert!(arc.try_sin()?.bounds() == (x.sin_round(Floor).0, x.sin_round(Ceiling).0));
    assert!(arc.try_cos()?.bounds() == (x.cos_round(Floor).0, x.cos_round(Ceiling).0));
    assert!(arc.try_tan()?.bounds() == (x.tan_round(Floor).0, x.tan_round(Ceiling).0));
    Ok(())
}

#[test]
fn large_arguments_and_width_overflow() -> Test {
    point(Bid32::MAX)?;
    point(-Dpd32::MAX)?;
    point(Bid64::MAX)?;
    point(-Dpd64::MAX)?;
    point(Bid96::MAX)?;
    point(-Dpd96::MAX)?;
    point(Bid128::MAX)?;
    point(-Dpd128::MAX)?;
    point(Bid256::parse_exact("1e32840")?)?;
    point(-Dpd256::parse_exact("1e32840")?)?;
    #[cfg(feature = "alloc")]
    {
        point(Bid256::MAX)?;
        point(-Dpd256::MAX)?;
    }
    #[cfg(not(feature = "alloc"))]
    {
        let x = Interval::singleton(Bid256::MAX)?;
        assert_eq!(x.try_sin(), Err(ConversionError::Range));
        assert_eq!(x.try_cos(), Err(ConversionError::Range));
        assert_eq!(x.try_tan(), Err(ConversionError::Range));
    }
    let bounds = (-Bid256::ONE, Bid256::ONE);
    for arc in [
        Interval::new(Bid256::MIN, Bid256::MAX)?,
        Interval::new(Bid256::MAX.next_down(), Bid256::MAX)?,
        Interval::new(Bid256::ZERO, Bid256::parse_exact("6.283185307179587")?)?,
    ] {
        assert_eq!(arc.try_sin()?.bounds(), bounds);
        assert_eq!(arc.try_cos()?.bounds(), bounds);
        assert_eq!(arc.try_tan(), Err(ConversionError::Invalid));
    }
    Ok(())
}
