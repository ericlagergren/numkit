//! Exact rectangle certificates against explicit linear and quadratic factors.
#![cfg(feature = "poly")]

use numkit::{
    Complex, ConversionError, Rational as Q, RationalPolynomial as P,
    RectangleRootCount::{BoundaryRoot, Certified},
    RootRectangle,
};

type Test = Result<(), ConversionError>;

fn point(x: i128, y: i128) -> Complex<Q> {
    Complex::new(Q::from_integer(x), Q::from_integer(y))
}

fn poly<const N: usize>(coefficients: [i128; N]) -> P {
    P::new(coefficients.map(Q::from_integer))
}

fn contains(region: &RootRectangle, z: &Complex<Q>) -> bool {
    region.lower.re < z.re
        && z.re < region.upper.re
        && region.lower.im < z.im
        && z.im < region.upper.im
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
                if contains(a, &z) {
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
        // The roots inside the narrow rectangle are i (double) and e + i.
        // At 10^-60 the coefficient 1 + e² has a 399-bit denominator.
        let report = p.isolate_roots_in_rectangle(&lo, &hi, &e, 32)?.unwrap();
        assert!(report.is_complete());
        assert_eq!(report.regions.len(), 2);
        for (root, count) in [(point(0, 1), 2), (Complex::new(e, Q::ONE), 1)] {
            let region = report.regions.iter().find(|r| contains(r, &root)).unwrap();
            assert_eq!((region.distinct, region.with_multiplicity), (1, count));
        }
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
    Ok(())
}

fn wide_monomial() -> Result<P, ConversionError> {
    let mut coefficients = vec![Q::ZERO; 18];
    coefficients[0] = Q::from_integer(10).checked_powi(80)?;
    Ok(P::new(coefficients))
}

#[test]
fn degree_seventeen_with_a_wide_coefficient() -> Test {
    let p = wide_monomial()?;
    let (lo, hi) = (point(-1, -1), point(1, 1));
    let report = p.isolate_roots_in_rectangle(&lo, &hi, &Q::ONE, 2)?.unwrap();
    // The sole root of 10^80 z^17 is at zero with multiplicity 17.
    // The midpoint hits the root, then the second vertical cut is 1/34.
    assert_eq!(report.attempts, 2);
    assert!(!report.is_complete());
    assert_eq!(report.regions.len(), 1);
    let region = &report.regions[0];
    assert!(contains(region, &point(0, 0)));
    assert_eq!((region.distinct, region.with_multiplicity), (1, 17));
    assert_eq!(region.lower, lo);
    assert_eq!(region.upper, Complex::new(Q::new(1, 34)?, Q::ONE));
    Ok(())
}

fn wide_corner() -> Result<Complex<Q>, ConversionError> {
    Ok(Complex::new(
        Q::ONE + Q::from_integer(10).checked_powi(-80)?,
        Q::ONE,
    ))
}

#[test]
fn budget_over_128_with_a_wide_corner_and_width() -> Test {
    let p = poly([1, 0]);
    let (lo, hi) = (point(-1, -1), wide_corner()?);
    let width = Q::from_integer(10).checked_powi(-90)?;
    for budget in [128, 129, 160] {
        let report = p
            .isolate_roots_in_rectangle(&lo, &hi, &width, budget)?
            .unwrap();
        // Each accepted child has at least a quarter of the parent side.
        // With at most 80 cuts along one axis, that side is still wider
        // than 10^-90 because both initial sides are at least 2 wide.
        assert_eq!(report.attempts, budget);
        assert!(!report.is_complete());
        assert_eq!(report.regions.len(), 1);
        let region = &report.regions[0];
        assert!(contains(region, &point(0, 0)));
        assert_eq!((region.distinct, region.with_multiplicity), (1, 1));
    }
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "run with --release --ignored --exact --nocapture"]
fn benchmark_rectangle_isolation() -> Test {
    use std::{hint::black_box, time::Instant};

    println!("case,degree,budget,attempts,median_ns");
    let (lo, hi) = (point(-2, -2), point(2, 2));
    for (name, p, upper, width, budget) in [
        ("ordinary", poly([1, 0, 1]), hi.clone(), Q::ONE, 32),
        ("wide_monomial", wide_monomial()?, hi, Q::ONE, 2),
        (
            "wide_corner_and_width",
            poly([1, 0]),
            wide_corner()?,
            Q::from_integer(10).checked_powi(-90)?,
            160,
        ),
    ] {
        let degree = p.degree().unwrap_or(0);
        let run = || {
            black_box(&p).isolate_roots_in_rectangle(
                black_box(&lo),
                black_box(&upper),
                black_box(&width),
                budget,
            )
        };
        let attempts = match run() {
            Err(ConversionError::Range) => {
                println!("{name},{degree},{budget},unsupported,unsupported");
                continue;
            }
            report => report?.unwrap().attempts,
        };
        let mut samples = [0; 7];
        for elapsed in &mut samples {
            let start = Instant::now();
            let _ = black_box(run()?);
            *elapsed = start.elapsed().as_nanos();
        }
        samples.sort_unstable();
        println!(
            "{name},{degree},{budget},{attempts},{}",
            samples[samples.len() / 2]
        );
    }
    Ok(())
}
