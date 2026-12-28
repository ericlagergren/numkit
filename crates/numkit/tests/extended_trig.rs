//! Decorated periodic images of bounded IEEE decimal intervals.

use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalConvert, DecimalTrigRound,
    Decoration, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval, Fixed32, Interval,
    IntervalEndpoint,
    Rounding::{Ceiling, Floor},
};

type E<T> = ExtendedInterval<T>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn check<T: DecimalTrigRound + IntervalEndpoint + Debug>() -> Test {
    let a = T::ONE;
    let b = T::try_from_exact(&Fixed32::<0>::from_raw(2))?;
    let x = E::new(Some(a), Some(b));
    let left = E::new(None, Some(b.tan_round(Ceiling).0)).weaken(Decoration::Trv);
    let right = E::new(Some(a.tan_round(Floor).0), None).weaken(Decoration::Trv);
    let entire = E::entire().weaken(Decoration::Trv);
    assert_eq!(x.try_tan_split()?, (left, Some(right)));
    assert_eq!(x.try_tan()?, entire);

    let weak = x.weaken(Decoration::Def);
    let finite = Interval::new(a, b)?;
    let sine = E::from(finite.try_sin()?).weaken(Decoration::Def);
    let cosine = E::from(finite.try_cos()?).weaken(Decoration::Def);
    assert_eq!(weak.try_sin()?, sine);
    assert_eq!(weak.try_cos()?, cosine);

    let lower = E::new(None, Some(a));
    let upper = E::new(Some(b), None).weaken(Decoration::Def);
    let unit = E::new(Some(a.try_neg()?), Some(a));
    for ray in [lower, upper, E::entire()] {
        assert_eq!(ray.try_sin()?, unit.weaken(ray.decoration()));
        assert_eq!(ray.try_cos()?, unit.weaken(ray.decoration()));
        assert_eq!(ray.try_tan()?, entire);
        assert_eq!(ray.try_tan_split()?, (entire, None));
    }
    for absent in [E::<T>::empty(), E::nai()] {
        assert_eq!(absent.try_sin()?, absent);
        assert_eq!(absent.try_cos()?, absent);
        assert_eq!(absent.try_tan()?, absent);
        assert_eq!(absent.try_tan_split()?, (absent, None));
    }
    Ok(())
}

#[test]
fn both_encodings_at_every_width() -> Test {
    check::<Bid32>()?;
    check::<Dpd32>()?;
    check::<Bid64>()?;
    check::<Dpd64>()?;
    check::<Bid96>()?;
    check::<Dpd96>()?;
    check::<Bid128>()?;
    check::<Dpd128>()?;
    check::<Bid256>()?;
    check::<Dpd256>()
}

#[test]
fn count_poles_independently_on_half_radian_grid() -> Test {
    let half = |n| Bid32::try_from_exact(&Fixed32::<1>::from_raw(5 * n));
    let entire = E::entire().weaken(Decoration::Trv);
    for lo in -15..=15 {
        for hi in lo..=15 {
            let (a, b) = (half(lo)?, half(hi)?);
            let arg = E::new(Some(a), Some(b)).weaken(Decoration::Def);
            // Each pole location is within two millionths. None is
            // this close to a grid point.
            let mut poles = 0;
            for k in [-5, -3, -1, 1, 3, 5] {
                if (lo * 500_000..=hi * 500_000).contains(&(k * 1_570_796)) {
                    poles += 1;
                }
            }
            let lower = a.tan_round(Floor).0;
            let upper = b.tan_round(Ceiling).0;
            let expected = if poles == 0 {
                let y = E::new(Some(lower), Some(upper));
                (y.weaken(Decoration::Def), None)
            } else if poles == 1 && upper < lower {
                let left = E::new(None, Some(upper)).weaken(Decoration::Trv);
                let right = E::new(Some(lower), None).weaken(Decoration::Trv);
                (left, Some(right))
            } else {
                (entire, None)
            };
            let hull = if poles == 0 { expected.0 } else { entire };
            assert_eq!(arg.try_tan()?, hull, "{lo} {hi}");
            assert_eq!(arg.try_tan_split()?, expected, "{lo} {hi}");
        }
    }
    Ok(())
}

#[test]
fn adjacent_poles_and_touching_rays() -> Test {
    let a = Bid64::parse_exact("1.570796326794896")?;
    let b = a.next_up();
    for (lo, hi) in [(a, b), (-b, -a)] {
        let x = E::new(Some(lo), Some(hi));
        let (left, right) = x.try_tan_split()?;
        let cap = hi.tan_round(Ceiling).0;
        let start = lo.tan_round(Floor).0;
        assert_eq!(left.bounds(), Some((None, Some(cap))));
        let right = right.ok_or(ConversionError::Invalid)?;
        assert_eq!(right.bounds(), Some((Some(start), None)));
    }

    let a = Bid32::parse_exact("0.5000004")?;
    let b = Bid32::parse_exact("3.641593")?;
    assert_eq!(a.tan_round(Floor).0, b.tan_round(Ceiling).0);
    let x = E::new(Some(a), Some(b));
    let entire = E::entire().weaken(Decoration::Trv);
    assert_eq!(x.try_tan_split()?, (entire, None));
    let y = E::new(Some(a.next_up()), Some(b));
    assert!(y.try_tan_split()?.1.is_some());
    Ok(())
}

#[test]
fn signed_zeros_and_width_overflow() -> Test {
    let z = Dpd64::ZERO;
    let x = E::new(Some(-z), Some(z));
    for y in [x.try_sin()?, x.try_tan()?, x.try_tan_split()?.0] {
        let (a, b) = y.bounds().ok_or(ConversionError::Invalid)?;
        assert!(a.is_some_and(|v| v == z && v.is_sign_negative()));
        assert!(b.is_some_and(|v| v == z && !v.is_sign_negative()));
    }
    let wide = E::new(Some(Bid256::MIN), Some(Bid256::MAX));
    let unit = E::new(Some(-Bid256::ONE), Some(Bid256::ONE));
    assert_eq!(wide.try_sin()?, unit);
    assert_eq!(wide.try_cos()?, unit);
    let entire = E::entire().weaken(Decoration::Trv);
    assert_eq!(wide.try_tan_split()?, (entire, None));
    Ok(())
}

#[test]
#[cfg(not(feature = "alloc"))]
fn reduction_failure_does_not_prove_a_pole() {
    let x = E::new(Some(Bid256::MAX), Some(Bid256::MAX));
    assert_eq!(x.try_tan(), Err(ConversionError::Range));
    assert_eq!(x.try_tan_split(), Err(ConversionError::Range));
}
