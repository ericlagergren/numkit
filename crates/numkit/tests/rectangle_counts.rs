//! Exact rectangle certificates against explicit linear and quadratic factors.
#![cfg(feature = "alloc")]

use numkit::{
    Complex, ConversionError, Rational as Q, RationalPolynomial as P,
    RectangleRootCount::{BoundaryRoot, Certified},
};

type Test = Result<(), ConversionError>;

fn point(x: i128, y: i128) -> Complex<Q> {
    Complex::new(Q::from_integer(x), Q::from_integer(y))
}

fn poly<const N: usize>(coefficients: [i128; N]) -> P {
    P::new(coefficients.map(Q::from_integer))
}

#[test]
fn orientation_and_fifth_shear() -> Test {
    let (lo, hi) = (point(-1, -1), point(1, 1));
    // z has one positive turn. Re + Im vanishes at opposite corners.
    for p in [poly([1, 0]), poly([-1, 0])] {
        assert_eq!(p.count_roots_in_rectangle(&lo, &hi)?, Certified(1));
        assert_eq!(p.count_roots_in_rectangle(&hi, &point(2, 2))?, Certified(0));
    }
    // z³ contributes three turns. Both vertical edges use V = −Re.
    assert_eq!(
        poly([1, 0, 0, 0]).count_roots_in_rectangle(&lo, &hi)?,
        Certified(3)
    );

    // P at the corners is 780(−k+i) for k = 1,3,4,2 in traversal order.
    // SymPy Poly.intervals(all=True, eps=1/100) isolates one root here,
    // between −1927/3072+12013i/6144 and −1271/2048+2009i/1024.
    let p = poly([15, -8, 83, -20, 450, -32, 332, -1640]);
    assert_eq!(
        p.count_roots_in_rectangle(&point(-1, 1), &point(1, 2))?,
        Certified(1)
    );
    Ok(())
}

#[test]
fn genuine_boundary_roots_and_extraneous_common_factors() -> Test {
    let p = poly([1, 0, 1]);
    // The image along the real edge is real with two nonreal zeros.
    assert_eq!(
        p.count_roots_in_rectangle(&point(-2, 0), &point(2, 2))?,
        Certified(1)
    );
    // The same edge polynomial has real zeros outside this segment.
    let real = poly([1, 0, -4]);
    assert_eq!(
        real.count_roots_in_rectangle(&point(-1, 0), &point(1, 2))?,
        Certified(0)
    );
    for (lo, hi) in [
        (point(-2, 1), point(2, 2)),
        (point(-2, 0), point(2, 1)),
        (point(0, 0), point(2, 2)),
        (point(-2, 0), point(0, 2)),
        (point(0, 1), point(1, 2)),
        (point(-1, 1), point(0, 2)),
        (point(-1, 0), point(0, 1)),
        (point(0, 0), point(1, 1)),
    ] {
        for q in [&p, &(&p * &p)] {
            assert_eq!(q.count_roots_in_rectangle(&lo, &hi)?, BoundaryRoot);
            assert_eq!(q.isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 8)?, None);
        }
    }
    // Irrational boundary points ±i√2 and ±√2.
    assert_eq!(
        poly([1, 0, 2]).count_roots_in_rectangle(&point(0, -2), &point(1, 2))?,
        BoundaryRoot
    );
    assert_eq!(
        poly([1, 0, -2]).count_roots_in_rectangle(&point(-2, 0), &point(2, 1))?,
        BoundaryRoot
    );
    Ok(())
}

fn factors() -> (P, [(i128, i128, usize); 6]) {
    let a = poly([1, 2]);
    let b = poly([1, -2, 2]);
    let p = &a * &a * poly([1, 0]) * &b * &b * poly([1, 2, 5]);
    (
        p,
        [
            (-2, 0, 2),
            (0, 0, 1),
            (1, 1, 2),
            (1, -1, 2),
            (-1, 2, 1),
            (-1, -2, 1),
        ],
    )
}

#[test]
fn exact_grid_with_multiplicities() -> Test {
    let (p, roots) = factors();
    for x in -3..=1 {
        for y in -3..=1 {
            for dx in [1, 2, 5] {
                for dy in [1, 2, 5] {
                    let mut expected = Certified(0);
                    for (a, b, count) in roots {
                        if !(x..=x + dx).contains(&a) || !(y..=y + dy).contains(&b) {
                            continue;
                        }
                        if a == x || a == x + dx || b == y || b == y + dy {
                            expected = BoundaryRoot;
                            break;
                        }
                        if let Certified(total) = &mut expected {
                            *total += count;
                        }
                    }
                    assert_eq!(
                        p.count_roots_in_rectangle(&point(x, y), &point(x + dx, y + dy))?,
                        expected,
                        "{x} {y} {dx} {dy}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn failed_midpoint_and_refinement_budget() -> Test {
    let (lo, hi) = (point(-2, -2), point(2, 2));
    let p = poly([1, 0, 1]);
    // x = 0 hits both roots. A one-attempt budget must keep the parent.
    let first = p.isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 1)?.unwrap();
    assert_eq!(first.attempts, 1);
    assert!(!first.is_complete());
    let [region] = first.regions.as_slice() else {
        panic!()
    };
    assert_eq!((&region.lower, &region.upper), (&lo, &hi));
    assert_eq!((region.distinct, region.with_multiplicity), (2, 2));

    // One distinct root already, but the side length exceeds the target.
    let repeated = poly([1, 0, 0]);
    let report = repeated
        .isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 0)?
        .unwrap();
    assert!(!report.is_complete());
    let exact = repeated
        .isolate_roots_in_rectangle(&lo, &hi, &Q::from_integer(4), 0)?
        .unwrap();
    assert!(exact.is_complete());
    assert_eq!(report.regions, exact.regions);
    assert_eq!(exact.regions[0].with_multiplicity, 2);
    Ok(())
}

#[test]
fn all_partial_reports_retain_all_roots() -> Test {
    let (lo, hi) = (point(-3, -3), point(3, 3));
    let (p, roots) = factors();
    for budget in [0, 1, 2, 5, 9, 23, 128] {
        let width = Q::new(1, 3)?;
        let report = p
            .isolate_roots_in_rectangle(&lo, &hi, &width, budget)?
            .unwrap();
        assert!(report.attempts <= budget);
        if !report.is_complete() {
            assert_eq!(report.attempts, budget);
        }
        if budget == 128 {
            assert!(report.is_complete());
            assert_eq!(report.regions.len(), roots.len());
        }
        let mut seen = 0;
        for (i, a) in report.regions.iter().enumerate() {
            let (l, h) = (&a.lower, &a.upper);
            assert!(lo.re <= l.re && l.re < h.re && h.re <= hi.re);
            assert!(lo.im <= l.im && l.im < h.im && h.im <= hi.im);
            for b in report.regions.iter().take(i) {
                assert!(
                    h.re <= b.lower.re
                        || h.im <= b.lower.im
                        || b.upper.re <= l.re
                        || b.upper.im <= l.im
                );
            }
            if report.is_complete() {
                assert!(&h.re - &l.re <= width && &h.im - &l.im <= width);
            }
            let mut actual = (0, 0);
            for (x, y, m) in roots {
                let z = point(x, y);
                if l.re < z.re && z.re < h.re && l.im < z.im && z.im < h.im {
                    actual.0 += 1;
                    actual.1 += m;
                }
            }
            assert_ne!(actual.0, 0);
            assert_eq!((a.distinct, a.with_multiplicity), actual);
            assert_eq!(p.count_roots_in_rectangle(l, h)?, Certified(actual.1));
            seen += actual.0;
        }
        assert_eq!(seen, roots.len());
    }
    Ok(())
}

#[test]
fn tiny_rational_separation_and_narrow_rectangle() -> Test {
    for exponent in [-37, -60] {
        let e = Q::from_integer(10).checked_powi(exponent)?;
        let a = poly([1, 0, 1]);
        let b = P::new([Q::ONE, -Q::from_integer(2) * &e, Q::ONE + &e * &e]);
        let p = &a * &a * b;
        let lo = Complex::new(-&e, Q::ONE - &e);
        let mid = Complex::new(&e * Q::new(1, 2)?, Q::ONE + &e);
        let hi = Complex::new(&e + &e, Q::ONE + &e);
        assert_eq!(p.count_roots_in_rectangle(&lo, &mid)?, Certified(2));
        assert_eq!(p.count_roots_in_rectangle(&lo, &hi)?, Certified(3));
        let result = p.isolate_roots_in_rectangle(&lo, &hi, &e, 32);
        if exponent == -60 {
            // The denominator in 1 + e² exceeds 256 bits after reduction.
            assert_eq!(result, Err(ConversionError::Range));
            continue;
        }
        let report = result?.unwrap();
        assert!(report.is_complete());
        assert_eq!(report.regions.len(), 2);
    }
    Ok(())
}

#[test]
fn constants_and_validation() -> Test {
    let (lo, hi) = (point(-1, -1), point(1, 1));
    let p = poly([-3]);
    let count = p.count_roots_in_rectangle(&lo, &hi)?;
    assert_eq!(count, Certified(0));
    assert_eq!(P::ZERO.count_roots_in_rectangle(&lo, &hi)?, BoundaryRoot);
    assert_eq!(
        P::ZERO.isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 2)?,
        None
    );
    let report = p.isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 2)?.unwrap();
    assert!(report.regions.is_empty() && report.is_complete());
    for z in [point(1, 0), point(0, 1), point(0, 2), point(2, 0)] {
        assert_eq!(
            p.count_roots_in_rectangle(&z, &hi),
            Err(ConversionError::Invalid)
        );
        assert_eq!(
            p.isolate_roots_in_rectangle(&z, &hi, &Q::ONE, 0),
            Err(ConversionError::Invalid)
        );
    }
    for width in [Q::ZERO, -Q::ONE] {
        assert_eq!(
            p.isolate_roots_in_rectangle(&lo, &hi, &width, 0),
            Err(ConversionError::Invalid)
        );
    }
    let large = Q::from_integer(10).checked_powi(80)?;
    let small = Q::from_integer(10).checked_powi(-80)?;
    let far = Complex::new(large.clone(), Q::ONE);
    for r in [
        p.isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 129),
        p.isolate_roots_in_rectangle(&lo, &far, &Q::ONE, 1),
        p.isolate_roots_in_rectangle(&lo, &hi, &small, 1),
        P::new([large, Q::ZERO]).isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 1),
        P::new(vec![Q::ONE; 18]).isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 1),
    ] {
        assert_eq!(r, Err(ConversionError::Range));
    }
    Ok(())
}
