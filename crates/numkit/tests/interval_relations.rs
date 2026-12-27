//! Interval relations against their definitions with quantifiers.
#![cfg(test)]

use numkit::{Bid32, ExtendedInterval, Fixed32, Interval};

type F = Fixed32<0>;
type I = ExtendedInterval<F>;

const NAMES: [&str; 7] = [
    "subset",
    "interior",
    "disjoint",
    "less",
    "strictly less",
    "precedes",
    "strictly precedes",
];

/// Elements on a grid of half units, with a window standing in for
/// infinity. An existential quantifier gets a wider window than a
/// universal one, so no artificial extremum lacks a larger element.
fn elements(x: Option<(i32, i32)>, window: i32) -> Vec<i32> {
    let Some((a, b)) = x else { return Vec::new() };
    let clip = |v: i32| {
        if v.abs() == i32::MAX {
            v.signum() * window
        } else {
            2 * v
        }
    };
    (clip(a)..=clip(b)).collect()
}

/// The definitions in IEEE 1788, table 10.7, on finite samples.
fn definitions(x: Option<(i32, i32)>, y: Option<(i32, i32)>) -> [bool; 7] {
    let (a, b) = (elements(x, 20), elements(y, 20));
    let (wide_a, wide_b) = (elements(x, 40), elements(y, 40));
    let all = |f: &dyn Fn(i32, i32) -> bool| a.iter().all(|a| b.iter().all(|b| f(*a, *b)));
    // Each element of x has a partner above and each of y a partner below.
    let paired = |f: &dyn Fn(i32, i32) -> bool| {
        a.iter().all(|a| wide_b.iter().any(|b| f(*a, *b)))
            && b.iter().all(|b| wide_a.iter().any(|a| f(*a, *b)))
    };
    [
        a.iter().all(|a| wide_b.contains(a)),
        a.iter()
            .all(|a| wide_b.iter().any(|b| b < a) && wide_b.iter().any(|b| b > a)),
        all(&|a, b| a != b),
        paired(&|a, b| a <= b),
        paired(&|a, b| a < b),
        all(&|a, b| a <= b),
        all(&|a, b| a < b),
    ]
}

fn relations(x: I, y: I) -> [bool; 7] {
    assert_eq!(x.subset(y), x.is_subset(y));
    assert_eq!(x.interior(y), x.is_interior(y));
    assert_eq!(x.disjoint(y), x.is_disjoint(y));
    assert_eq!(x.less(y), x.is_less(y));
    [
        x.is_subset(y),
        x.is_interior(y),
        x.is_disjoint(y),
        x.is_less(y),
        x.is_strictly_less(y),
        x.precedes(y),
        x.strictly_precedes(y),
    ]
}

#[test]
fn quantifiers() {
    let mut sets = vec![None];
    for a in [-i32::MAX, -3, -2, -1, 0, 1, 2, 3] {
        for b in [-3, -2, -1, 0, 1, 2, 3, i32::MAX] {
            if a <= b {
                sets.push(Some((a, b)));
            }
        }
    }
    let bound = |v: i32| (v.abs() != i32::MAX).then(|| F::from_raw(v));
    let set = |x: Option<(i32, i32)>| x.map_or(I::empty(), |(a, b)| I::new(bound(a), bound(b)));
    for &x in &sets {
        for &y in &sets {
            let want = definitions(x, y);
            let (i, j) = (set(x), set(y));
            assert_eq!(relations(i, j), want, "{x:?} {y:?} {NAMES:?}");
            assert_eq!(relations(I::ill(), j), [false; 7]);
            assert_eq!(relations(i, I::ill()), [false; 7]);

            let closed = |x: I| match x.bounds() {
                Some((Some(a), Some(b))) => Interval::new(a, b).ok(),
                _ => None,
            };
            if let (Some(i), Some(j)) = (closed(i), closed(j)) {
                let got = [
                    i.is_subset(&j),
                    i.is_interior(&j),
                    i.is_disjoint(&j),
                    i.is_less(&j),
                    i.is_strictly_less(&j),
                    i.precedes(&j),
                    i.strictly_precedes(&j),
                ];
                assert_eq!(got, want, "{x:?} {y:?} {NAMES:?}");
                let (Some((a, b)), Some((c, d))) = (x, y) else {
                    panic!("bounded");
                };
                let n = F::from_raw;
                assert_eq!(i.min(j).bounds(), (n(a.min(c)), n(b.min(d))));
                assert_eq!(i.max(j).bounds(), (n(a.max(c)), n(b.max(d))));
            }
        }
    }
    assert_eq!(relations(I::ill(), I::ill()), [false; 7]);
}

#[test]
fn zeros_and_quanta() {
    let zero = |z: Bid32| ExtendedInterval::new(Some(z), Some(z));
    let (a, b) = (zero(-Bid32::ZERO), zero(Bid32::ZERO));
    for (a, b) in [(a, b), (b, a)] {
        assert!(a.is_subset(b) && a.is_less(b) && a.precedes(b));
        assert!(!a.is_disjoint(b) && !a.strictly_precedes(b) && !a.is_strictly_less(b));
        assert!(!a.is_interior(b));
    }
    let x: Interval<Bid32> = "[1, 2]".parse().unwrap();
    let y: Interval<Bid32> = "[1.0, 2.00]".parse().unwrap();
    assert!(x.is_subset(&y) && y.is_subset(&x) && !x.is_interior(&y));
    assert_eq!(x.min(y), x);
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_precision() {
    use numkit::Decimal;

    let x: Interval<Decimal> = "[1, 3]".parse().unwrap();
    let y: Interval<Decimal> = "[2.000, 1E+40]".parse().unwrap();
    assert!(x.is_strictly_less(&y) && !x.precedes(&y) && !x.is_disjoint(&y));
    assert_eq!(x.clone().min(y.clone()), x);
    assert_eq!(x.max(y.clone()), y);
}

#[test]
fn extrema_keep_both_signs_of_zero() -> Result<(), numkit::ConversionError> {
    use numkit::DecimalArithmetic;
    let negative = Interval::singleton(Bid32::ZERO.try_neg()?)?;
    let positive = Interval::singleton(Bid32::ZERO)?;
    for (a, b) in [(negative, positive), (positive, negative)] {
        assert!(a.min(b).into_bounds().0.is_sign_negative());
        assert!(!a.max(b).into_bounds().1.is_sign_negative());
    }
    Ok(())
}
