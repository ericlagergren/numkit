//! Integer-valued images, discontinuities and decoration propagation.

use numkit::{Bid32, ConversionError, Decoration, ExtendedInterval, Fixed32, Interval, Rounding};

type F = Fixed32<1>;
type I = ExtendedInterval<F>;
type Test = Result<(), ConversionError>;

fn range(a: i32, b: i32) -> I {
    I::new(Some(F::from_raw(a)), Some(F::from_raw(b)))
}

#[test]
fn finite_grid_agrees_with_closed_intervals() -> Test {
    for mode in [
        Rounding::Down,
        Rounding::Up,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfEven,
        Rounding::HalfFloor,
        Rounding::HalfCeiling,
        Rounding::ZeroFiveUp,
    ] {
        for lo in -66..=66 {
            for hi in lo..=lo + 20 {
                let x = Interval::new(F::from_raw(lo), F::from_raw(hi))?;
                let z = x.try_round_to_int(mode)?;
                let got = I::from(x).try_round_to_int(mode)?;
                assert_eq!(got.bounds(), I::from(z).bounds());
                assert_eq!(
                    got.decoration() == Decoration::Def,
                    z.lower() != z.upper(),
                    "{lo} {hi} {mode:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn jumps_and_one_sided_ties() -> Test {
    assert_eq!(range(11, 19).try_floor()?.decoration(), Decoration::Com);
    assert_eq!(range(10, 19).try_floor()?.decoration(), Decoration::Dac);
    assert_eq!(range(11, 20).try_floor()?.decoration(), Decoration::Def);
    assert_eq!(range(-19, -10).try_ceil()?.decoration(), Decoration::Dac);
    assert_eq!(range(-9, 9).try_trunc()?.decoration(), Decoration::Com);
    assert_eq!(
        range(0, 0).try_round_to_int(Rounding::Up)?.decoration(),
        Decoration::Dac
    );
    assert_eq!(
        range(15, 24)
            .try_round_to_int(Rounding::HalfEven)?
            .decoration(),
        Decoration::Dac
    );
    assert_eq!(
        range(-15, -14)
            .try_round_to_int(Rounding::HalfEven)?
            .decoration(),
        Decoration::Def
    );
    assert_eq!(
        range(-15, -14)
            .try_round_to_int(Rounding::HalfCeiling)?
            .decoration(),
        Decoration::Dac
    );
    assert_eq!(
        range(16, 24)
            .try_round_to_int(Rounding::HalfDown)?
            .decoration(),
        Decoration::Com
    );
    Ok(())
}

#[test]
fn unbounded_empty_and_nai() -> Test {
    let ray = I::new(None, Some(F::from_raw(13))).try_ceil()?;
    assert_eq!(ray.bounds(), Some((None, Some(F::from_raw(20)))));
    assert_eq!(ray.decoration(), Decoration::Def);
    assert_eq!(
        I::entire().try_floor()?,
        I::entire().weaken(Decoration::Def)
    );
    assert_eq!(I::nai(), I::ill());
    assert!(I::nai().try_trunc()?.is_nai());
    assert!(!I::empty().is_nai());
    assert_eq!(I::empty().try_floor()?, I::empty());
    assert_eq!(range(0, 1).weaken(Decoration::Ill), I::nai());
    assert_eq!(I::nai().weaken(Decoration::Com), I::nai());
    assert_eq!(I::empty().weaken(Decoration::Def), I::empty());
    Ok(())
}

#[test]
fn downstream_operations_retain_the_weakest_guarantee() -> Test {
    let x = range(10, 20).try_floor()?;
    let y = range(10, 10);
    for z in [
        x.weaken(Decoration::Dac),
        x.hull(y),
        x.intersection(y),
        x.try_mul(y)?,
        y.try_div(x)?,
        x.try_sqrt()?,
    ] {
        assert_eq!(z.decoration(), Decoration::Def);
    }
    let partial = range(-1, 20).try_sqrt()?;
    assert_eq!(partial.try_floor()?.decoration(), Decoration::Trv);
    assert_eq!(partial.try_add(x)?.decoration(), Decoration::Trv);
    Ok(())
}

#[test]
fn finite_overflow_and_signed_zero() -> Test {
    assert_eq!(
        range(i32::MAX, i32::MAX).try_ceil(),
        Err(ConversionError::Range)
    );
    assert_eq!(
        range(i32::MIN, i32::MIN).try_floor(),
        Err(ConversionError::Range)
    );
    let z = ExtendedInterval::new(Some(-Bid32::ZERO), Some(Bid32::ZERO)).try_trunc()?;
    let Some((Some(a), Some(b))) = z.bounds() else {
        return Err(ConversionError::Invalid);
    };
    assert!(a.is_sign_negative() && !b.is_sign_negative());
    assert_eq!(z.decoration(), Decoration::Com);
    Ok(())
}
