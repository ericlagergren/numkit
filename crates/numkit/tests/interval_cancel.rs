//! Cancellative operations against exact widths and integer endpoints.
#![cfg(test)]

use numkit::{
    Bid32, Bid256, Compact64, ConversionError, Decoration, ExtendedInterval, Fixed32, Interval,
};

type F = Fixed32<0>;
type I = ExtendedInterval<F>;

fn closed(a: i32, b: i32) -> Interval<F> {
    Interval::new(F::from_raw(a), F::from_raw(b)).unwrap()
}

#[test]
fn integer_grid() {
    for a in -3..=3 {
        for b in a..=3 {
            for c in -3..=3 {
                for d in c..=3 {
                    let (x, y) = (closed(a, b), closed(c, d));
                    let (sub, add) = (x.try_cancel_sub(y), x.try_cancel_add(y));
                    let (i, j) = (I::from(x), I::from(y));
                    let (wide_sub, wide_add) =
                        (i.try_cancel_sub(j).unwrap(), i.try_cancel_add(j).unwrap());
                    assert_eq!(wide_sub.decoration(), Decoration::Trv);
                    assert_eq!(wide_add.decoration(), Decoration::Trv);
                    if d - c > b - a {
                        assert_eq!(sub, Err(ConversionError::Invalid));
                        assert_eq!(add, Err(ConversionError::Invalid));
                        assert_eq!(wide_sub.bounds(), Some((None, None)));
                        assert_eq!(wide_add.bounds(), Some((None, None)));
                    } else {
                        assert_eq!(sub, Ok(closed(a - c, b - d)));
                        assert_eq!(add, Ok(closed(a + d, b + c)));
                        assert_eq!(wide_sub.bounds(), I::from(sub.unwrap()).bounds());
                        assert_eq!(wide_add.bounds(), I::from(add.unwrap()).bounds());
                        // Adding back restores the original interval.
                        assert_eq!(sub.unwrap().try_add(y), Ok(x));
                        assert_eq!(add.unwrap().try_sub(y), Ok(x));
                    }
                    assert_eq!(x.try_add(y).unwrap().try_cancel_sub(y), Ok(x));
                }
            }
        }
    }
}

#[test]
fn empty_and_unbounded() {
    let (ill, empty, all) = (I::ill(), I::empty(), I::entire());
    let x = I::from(closed(1, 2));
    let ray = I::new(Some(F::from_raw(1)), None);
    for f in [I::try_cancel_sub, I::try_cancel_add] {
        for y in [x, empty, ray, ill] {
            assert_eq!(f(ill, y), Ok(ill));
            assert_eq!(f(y, ill), Ok(ill));
        }
        assert_eq!(f(empty, x), Ok(empty));
        assert_eq!(f(empty, empty), Ok(empty));
        for (a, b) in [
            (x, empty),
            (empty, ray),
            (ray, x),
            (x, ray),
            (ray, ray),
            (ray, empty),
        ] {
            let got = f(a, b).unwrap();
            assert_eq!(got.bounds(), all.bounds());
            assert_eq!(got.decoration(), Decoration::Trv);
        }
    }
}

#[test]
fn exact_widths() {
    let read = |s: &str| s.parse::<Interval<Bid32>>().unwrap();
    // The widths differ in the 90th place, far below either rounding.
    let x = read("[0, 1]");
    let wider = read("[-1E-90, 1]");
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(x.try_cancel_sub(wider), invalid);
    assert_eq!(x.try_cancel_add(wider), invalid);
    let y = wider.try_cancel_sub(x).unwrap();
    assert_eq!(y.bounds(), read("[-1E-90, 0]").bounds());
    assert!(y.try_add(x).unwrap().encloses(wider));
    // A quarter of the least difference still has a sign.
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    let unit = Interval::new(Bid32::ZERO, tiny).unwrap();
    let double = Interval::new(-tiny, tiny).unwrap();
    assert_eq!(unit.try_cancel_sub(double), invalid);
    assert_eq!(
        double.try_cancel_sub(unit).unwrap().bounds(),
        (-tiny, Bid32::ZERO)
    );
    // Widths can exceed the finite range.
    let whole = Interval::new(Bid32::MIN, Bid32::MAX).unwrap();
    assert_eq!(
        whole.try_cancel_sub(whole).unwrap().bounds(),
        (Bid32::ZERO, Bid32::ZERO)
    );
    assert_eq!(
        whole.try_cancel_add(whole).unwrap().bounds(),
        (Bid32::ZERO, Bid32::ZERO)
    );
    assert_eq!(x.try_cancel_sub(whole), invalid);
    let x = Interval::new(Bid256::MIN, Bid256::MIN_POSITIVE_SUBNORMAL).unwrap();
    let y = Interval::new(Bid256::MIN, Bid256::ZERO).unwrap();
    assert!(x.try_cancel_sub(y).is_ok());
    assert_eq!(y.try_cancel_sub(x), Err(ConversionError::Invalid));

    // Rounding is outward and the original stays covered.
    let x = read("[1.000001, 3.000002]");
    let y = read("[1.234567E-9, 1E-3]");
    let z = x.try_cancel_sub(y).unwrap();
    assert_eq!(z.to_string(), "[1.000000, 2.999002]");
    assert!(z.try_add(y).unwrap().encloses(x));

    // Signed minima have no negation.
    let (min, max) = (i32::MIN, i32::MAX);
    assert_eq!(
        closed(min, max).try_cancel_sub(closed(min, 0)),
        Ok(closed(0, max))
    );
    assert_eq!(
        closed(min, 0).try_cancel_sub(closed(min, max)),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        closed(min, 0).try_cancel_sub(closed(-9, 9)),
        Ok(closed(min + 9, -9))
    );
    assert_eq!(
        closed(-9, 9).try_cancel_sub(closed(min, 0)),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        closed(min, min).try_cancel_sub(closed(min, min)),
        Ok(closed(0, 0))
    );
    assert_eq!(
        closed(0, max).try_cancel_add(closed(0, 1)),
        Ok(closed(1, max))
    );
    assert_eq!(
        closed(0, max).try_cancel_sub(closed(-2, -1)),
        Err(ConversionError::Range)
    );

    let x: Interval<Compact64> = "[0.1, 5]".parse().unwrap();
    let y: Interval<Compact64> = "[0.001, 4.9]".parse().unwrap();
    assert_eq!(x.try_cancel_sub(y).unwrap().to_string(), "[0.099, 0.1]");
}

#[test]
fn runtime_minimum_widths() {
    let n = numkit::Scaled128::new;
    let h = n(i128::MIN, 0);
    let x = Interval::new(n(-3, -38), h).unwrap();
    let y = Interval::new(n(-2, -38), h).unwrap();
    let z = Interval::new(n(-2, -38), n(i128::MIN, 1)).unwrap();
    assert_eq!(x.try_cancel_sub(y).unwrap().bounds(), (n(-1, -38), n(0, 0)));
    for (a, b) in [(y, x), (x, z)] {
        assert_eq!(a.try_cancel_sub(b), Err(ConversionError::Invalid));
        assert_eq!(a.try_cancel_add(b), Err(ConversionError::Invalid));
        assert_eq!(
            ExtendedInterval::from(a)
                .try_cancel_sub(ExtendedInterval::from(b))
                .unwrap()
                .bounds(),
            Some((None, None))
        );
    }
    let u = Interval::new(h, n(0, 0)).unwrap();
    let v = Interval::new(n(i128::MIN, 1), n(1, 0)).unwrap();
    assert_eq!(v.try_cancel_sub(u), Err(ConversionError::Invalid));
}
