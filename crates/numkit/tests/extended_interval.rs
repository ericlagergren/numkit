//! Extended sets and directed operations on partial domains.
use numkit::{ConversionError, Decoration, ExtendedInterval, Fixed32, Interval, d32};

type I = ExtendedInterval<Fixed32<0>>;
const N: fn(i32) -> Fixed32<0> = Fixed32::from_raw;

fn closed(a: i32, b: i32) -> I {
    I::new(Some(N(a)), Some(N(b)))
}

#[test]
fn sets_and_decorations() -> Result<(), ConversionError> {
    let empty = I::empty();
    let ill = closed(2, 1);
    let all = I::entire();
    let x = closed(2, 3);
    assert_eq!(I::from(Interval::new(N(2), N(3))?), x);
    assert_eq!(x.decoration(), Decoration::Com);
    assert!(ill.is_ill() && !ill.is_empty());
    assert!(empty.is_empty() && !empty.is_ill());
    assert!(!ill.contains(N(0)));
    assert!(all.contains(Fixed32::MIN));
    assert!(all.contains(Fixed32::MAX));
    assert_eq!(all.decoration(), Decoration::Dac);
    assert_eq!(ill.hull(all), ill);
    assert_eq!(ill.try_div(empty)?, ill);
    assert_eq!(empty.try_div(all)?, empty);
    assert_eq!(x.hull(empty).bounds(), x.bounds());
    assert_eq!(x.hull(empty).decoration(), Decoration::Trv);
    assert_eq!(x.hull(closed(7, 8)), closed(2, 8));
    assert_eq!(I::new(None, Some(N(3))).hull(I::new(Some(N(4)), None)), all);
    assert!(ExtendedInterval::new(Some(d32::NAN), None).is_ill());
    assert!(ExtendedInterval::new(None, Some(d32::INFINITY)).is_ill());
    assert!(!ExtendedInterval::entire().contains(d32::INFINITY));
    Ok(())
}

#[test]
fn roots() -> Result<(), ConversionError> {
    assert_eq!(I::ill().try_sqrt()?, I::ill());
    assert_eq!(closed(-9, -1).try_sqrt()?, I::empty());
    let x = closed(-1, 10).try_sqrt()?;
    assert_eq!(x.bounds(), closed(0, 4).bounds());
    assert_eq!(x.decoration(), Decoration::Trv);
    assert_eq!(x.try_sqrt()?.decoration(), Decoration::Trv);
    assert_eq!(closed(2, 9).try_sqrt()?, closed(1, 3));
    assert_eq!(I::entire().try_sqrt()?.bounds(), Some((Some(N(0)), None)));
    Ok(())
}

#[test]
fn division_at_zero_and_infinity() -> Result<(), ConversionError> {
    let x = closed(6, 9);
    let zero = closed(0, 0);
    let cross = closed(-2, 3);
    let (a, b) = x.try_div_split(cross)?;
    assert_eq!(a.bounds(), Some((None, Some(N(-3)))));
    assert_eq!(b.unwrap().bounds(), Some((Some(N(2)), None)));
    assert_eq!(a.decoration(), Decoration::Trv);
    let (a, b) = closed(-9, -6).try_div_split(cross)?;
    assert_eq!(a.bounds(), Some((None, Some(N(-2)))));
    assert_eq!(b.unwrap().bounds(), Some((Some(N(3)), None)));
    assert_eq!(x.try_div(cross)?.bounds(), I::entire().bounds());
    assert_eq!(x.try_div(zero)?, I::empty());
    assert_eq!(zero.try_div(cross)?.bounds(), zero.bounds());
    assert_eq!(cross.try_div_split(cross)?.1, None);
    assert_eq!(x.try_div(closed(0, 3))?.bounds(), Some((Some(N(2)), None)));
    assert_eq!(
        x.try_div(closed(-2, 0))?.bounds(),
        Some((None, Some(N(-3))))
    );
    assert_eq!(
        x.try_div(I::new(Some(N(2)), None))?.bounds(),
        closed(0, 5).bounds()
    );
    assert_eq!(I::entire().try_div(x)?, I::entire());
    assert_eq!(
        I::new(None, Some(N(-2))).try_div(closed(-2, -1))?,
        I::new(Some(N(1)), None)
    );
    assert_eq!(
        closed(i32::MIN, 0).try_div(closed(-1, -1)),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn exact_quotient_grid() -> Result<(), ConversionError> {
    for a in -4..=4 {
        for b in a..=4 {
            for c in -4..=4 {
                for d in c..=4 {
                    let (left, right) = closed(a, b).try_div_split(closed(c, d))?;
                    if let Some(second) = right {
                        let (_, Some(l)) = left.bounds().unwrap() else {
                            panic!("missing upper")
                        };
                        let (Some(r), _) = second.bounds().unwrap() else {
                            panic!("missing lower")
                        };
                        assert!(l < r);
                    }
                    // Sample half units and check each exact ratio by cross multiplication.
                    for n in 2 * a..=2 * b {
                        for m in 2 * c..=2 * d {
                            if m == 0 {
                                continue;
                            }
                            let contains = |x: I| {
                                x.bounds().is_some_and(|(lo, hi)| {
                                    let p = n * m.signum();
                                    lo.is_none_or(|y| y.raw() * m.abs() <= p)
                                        && hi.is_none_or(|y| y.raw() * m.abs() >= p)
                                })
                            };
                            assert!(contains(left) || right.is_some_and(contains));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn signed_zero_and_overlapping_rounded_branches() -> Result<(), ConversionError> {
    let signed = ExtendedInterval::new(Some(-d32::ZERO), Some(d32::ZERO));
    let one = ExtendedInterval::new(Some(d32::ONE), Some(d32::ONE));
    assert!(one.try_div(signed)?.is_empty());
    let touching = ExtendedInterval::new(Some(-d32::ZERO), Some(d32::ONE));
    assert_eq!(
        one.try_div(touching)?.bounds(),
        Some((Some(d32::ONE), None))
    );

    // The two rays start at ±1/3. On an integer grid both round to zero.
    let (hull, other) = closed(1, 1).try_div_split(closed(-3, 3))?;
    assert!(other.is_none());
    assert_eq!(hull.bounds(), I::entire().bounds());
    assert_eq!(hull.decoration(), Decoration::Trv);
    Ok(())
}
