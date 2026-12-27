//! Exact counts including repeated, clustered and boundary roots.
#![cfg(feature = "alloc")]

use core::ops::Bound::{Excluded, Included, Unbounded};

use numkit::{ConversionError, Rational as Q, RationalPolynomial as P, RealRootCount};

fn expected(distinct: usize, with_multiplicity: usize) -> RealRootCount {
    RealRootCount {
        distinct,
        with_multiplicity,
    }
}

fn poly<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(Q::from_integer))
}

#[test]
fn constants_and_reversed_ranges() {
    assert!(P::ZERO.real_root_counter().is_none());
    let constant = poly([-3]).real_root_counter().unwrap();
    assert_eq!(constant.count(..), expected(0, 0));
    let p = poly([-1, 0, 1, 0]).real_root_counter().unwrap();
    assert_eq!(p.count(..), expected(3, 3));
    assert_eq!(p.count(Q::ONE..=-Q::ONE), expected(0, 0));
    assert_eq!(
        p.count((Excluded(Q::ONE), Excluded(Q::ONE))),
        expected(0, 0)
    );
    assert_eq!(p.count((Excluded(Q::ZERO), Unbounded)), expected(1, 1));
    assert_eq!(p.count((Unbounded, Included(Q::ZERO))), expected(2, 2));
}

#[test]
fn every_boundary_convention() -> Result<(), ConversionError> {
    let roots = [Q::new(-3, 2)?, Q::ZERO, Q::new(1, 3)?, Q::new(4, 3)?];
    let mut p = poly([-3, 0, -6]); // no real roots
    for (i, r) in roots.iter().enumerate() {
        for _ in 0..=i {
            p *= &P::new([Q::ONE, -r]);
        }
    }
    let counter = p.real_root_counter().unwrap();
    assert_eq!(counter.count(..), expected(4, 10));
    for a in &roots {
        for b in &roots {
            for lo in [Included(a), Excluded(a)] {
                for hi in [Included(b), Excluded(b)] {
                    let mut want = expected(0, 0);
                    for (i, r) in roots.iter().enumerate() {
                        let left = r > a || (r == a && lo == Included(a));
                        let right = r < b || (r == b && hi == Included(b));
                        if left && right {
                            want.distinct += 1;
                            want.with_multiplicity += i + 1;
                        }
                    }
                    assert_eq!(counter.count((lo, hi)), want);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn degree_drops_and_irrational_roots() -> Result<(), ConversionError> {
    for (coefficients, roots) in [
        ([1, 0, 0, 0, 1, 0, 1], 0),
        ([1, 0, 0, 0, -7, 0, 1], 4),
        ([1, 0, -14, 0, 49, 0, -36], 6),
        ([-1, 0, 0, 0, 0, 0, 1], 2),
    ] {
        assert_eq!(
            poly(coefficients).real_root_counter().unwrap().count(..),
            expected(roots, roots)
        );
    }
    // The derivative of x²-2 vanishes at zero. It must be skipped
    // when counting sign changes there.
    let q = poly([1, 0, -2]);
    let c = (&q * &q * &q).real_root_counter().unwrap();
    assert_eq!(c.count(..Q::ZERO), expected(1, 3));
    assert_eq!(c.count(Q::ZERO..), expected(1, 3));
    assert_eq!(c.count(Q::new(7, 5)?..Q::new(10, 7)?), expected(1, 3));
    assert_eq!(c.count(-Q::ONE..=Q::ONE), expected(0, 0));
    Ok(())
}

#[test]
fn roots_closer_than_decimal_working_precision() -> Result<(), ConversionError> {
    let step = Q::from_integer(10).checked_powi(-250)?;
    let a = Q::ONE;
    let b = &a + &step;
    let c = &b + &step;
    let first = P::new([Q::ONE, -&a]);
    let second = P::new([Q::ONE, -&b]);
    let third = P::new([Q::ONE, -&c]);
    let counter = (&first * &second * &second * &third)
        .real_root_counter()
        .unwrap();
    assert_eq!(counter.count(a.clone()..=c.clone()), expected(3, 4));
    assert_eq!(counter.count((Excluded(a), Excluded(c))), expected(1, 2));
    assert_eq!(counter.count(b.clone()..=b), expected(1, 2));
    Ok(())
}

#[test]
fn wilkinson_perturbation() -> Result<(), ConversionError> {
    let p = (1..=20).fold(poly([1]), |p, i| p * poly([1, -i]));
    let c = p.real_root_counter().unwrap();
    for i in 0..=20 {
        assert_eq!(
            c.count(..=Q::from_integer(i)),
            expected(i as usize, i as usize)
        );
    }
    let mut coefficients = p.into_coefficients();
    coefficients[1] -= Q::new(1, 1 << 23)?;
    let changed = P::new(coefficients).real_root_counter().unwrap();
    assert_eq!(changed.count(..), expected(10, 10));
    assert_eq!(
        changed.count(Q::ZERO..=Q::from_integer(21)),
        expected(10, 10)
    );
    Ok(())
}

#[test]
fn all_small_cubics_against_discriminant() {
    // Independent classification. A repeated cubic root is triple iff
    // the derivative also has a repeated root.
    for a in (-3_i128..=3).filter(|&a| a != 0) {
        for b in -3_i128..=3 {
            for c in -3_i128..=3 {
                for d in -3_i128..=3 {
                    let delta = 18 * a * b * c * d - 4 * b.pow(3) * d + b * b * c * c
                        - 4 * a * c.pow(3)
                        - 27 * a * a * d * d;
                    let want = if delta > 0 {
                        expected(3, 3)
                    } else if delta < 0 {
                        expected(1, 1)
                    } else if b * b == 3 * a * c {
                        expected(1, 3)
                    } else {
                        expected(2, 3)
                    };
                    let p = poly([a, b, c, d]);
                    assert_eq!(p.real_root_counter().unwrap().count(..), want, "{p:?}");
                }
            }
        }
    }
}
