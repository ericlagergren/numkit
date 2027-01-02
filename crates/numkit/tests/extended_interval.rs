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
fn set_relations_on_an_integer_grid() {
    let mut sets = vec![I::empty(), I::entire()];
    for a in -2..=2 {
        sets.push(I::new(None, Some(N(a))));
        sets.push(I::new(Some(N(a)), None));
        for b in a..=2 {
            sets.push(closed(a, b));
        }
    }
    // Every finite endpoint is integral. Include one witness beyond
    // each end to distinguish rays from every bounded set in the grid.
    let points = |x: I| (-3..=3).filter(move |&n| x.contains(N(n)));
    for &x in &sets {
        for &y in &sets {
            let common = x.intersection(y);
            assert_eq!(common, y.intersection(x));
            assert!(!common.is_ill());
            for n in -3..=3 {
                assert_eq!(common.contains(N(n)), x.contains(N(n)) && y.contains(N(n)));
            }
            assert_eq!(x.disjoint(y), common.is_empty());
            assert_eq!(x.subset(y), points(x).all(|n| y.contains(N(n))));
            assert_eq!(
                x.interior(y),
                points(x).all(|n| y.contains(N(n - 1)) && y.contains(N(n + 1)))
            );
            assert_eq!(x.precedes(y), points(x).all(|m| points(y).all(|n| m <= n)));
            assert_eq!(
                x.less(y),
                points(x).all(|m| points(y).any(|n| m <= n))
                    && points(y).all(|n| points(x).any(|m| m <= n))
            );
        }
    }
}

#[test]
fn empty_and_ill_propagation() -> Result<(), ConversionError> {
    let empty = I::empty();
    let ill = I::ill();
    assert_eq!(ill.try_neg()?, ill);
    assert_eq!(empty.try_neg()?, empty);
    for other in [ill, empty, I::entire(), closed(0, 1)] {
        for (x, y) in [(ill, other), (other, ill)] {
            assert!(!x.subset(y));
            assert!(!x.interior(y));
            assert!(!x.less(y));
            assert!(!x.precedes(y));
            assert!(!x.disjoint(y));
            assert_eq!(x.intersection(y), ill);
            assert_eq!(x.try_add(y)?, ill);
            assert_eq!(x.try_sub(y)?, ill);
        }
        if !other.is_ill() {
            assert_eq!(empty.try_add(other)?, empty);
            assert_eq!(other.try_add(empty)?, empty);
            assert_eq!(empty.try_sub(other)?, empty);
            assert_eq!(other.try_sub(empty)?, empty);
        }
    }
    Ok(())
}

#[test]
fn rays_and_weakened_decorations() -> Result<(), ConversionError> {
    let left = I::new(None, Some(N(3)));
    let right = I::new(Some(N(2)), None);
    let common = left.intersection(right);
    assert_eq!(common.bounds(), closed(2, 3).bounds());
    assert_eq!(common.decoration(), Decoration::Dac);
    assert_eq!(left.try_neg()?, I::new(Some(N(-3)), None));
    assert_eq!(left.try_add(right)?, I::entire());
    assert_eq!(left.try_add(left)?, I::new(None, Some(N(6))));
    assert_eq!(left.try_sub(right)?, I::new(None, Some(N(1))));
    assert_eq!(right.try_sub(left)?, I::new(Some(N(-1)), None));
    assert_eq!(right.try_sub(right)?, I::entire());
    let partial = closed(-1, 4).try_sqrt()?;
    for value in [
        partial.intersection(common),
        partial.try_neg()?,
        partial.try_add(common)?,
        common.try_sub(partial)?,
    ] {
        assert!(!value.is_empty());
        assert_eq!(value.decoration(), Decoration::Trv);
    }
    Ok(())
}

#[test]
fn finite_bounds_round_outward_or_fail() -> Result<(), ConversionError> {
    let point = |x| ExtendedInterval::new(Some(x), Some(x));
    let one = d32::ONE;
    let tiny = point(d32::MIN_POSITIVE_SUBNORMAL);
    assert_eq!(
        point(one).try_add(tiny)?.bounds(),
        Some((Some(one), Some(one.next_up())))
    );
    assert_eq!(
        point(one).try_sub(tiny)?.bounds(),
        Some((Some(one.next_down()), Some(one)))
    );
    // Even a lower bound that saturates to a finite word signals overflow.
    let ray = ExtendedInterval::new(Some(d32::MAX), None);
    assert_eq!(ray.try_add(ray), Err(ConversionError::Range));
    let min = closed(i32::MIN, i32::MIN);
    assert_eq!(min.try_neg(), Err(ConversionError::Range));
    assert_eq!(min.try_sub(min)?, closed(0, 0));
    assert_eq!(min.try_sub(closed(1, 1)), Err(ConversionError::Range));
    let zero = point(d32::ZERO);
    let negative = zero.try_neg()?;
    assert!(negative.subset(zero) && zero.subset(negative));
    assert!(!negative.disjoint(zero));
    assert!(negative.bounds().unwrap().0.unwrap().is_sign_negative());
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
