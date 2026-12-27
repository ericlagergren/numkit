//! Exact coverage, multiplicity and split limits under Sturm subdivision.
#![cfg(feature = "alloc")]

use core::ops::{
    Bound::{Excluded, Included},
    RangeBounds,
};

use numkit::{
    ConversionError, Rational as Q, RationalPolynomial as P, RealRootCount, RealRootCounter,
    RealRootIsolation, RealRootRegion as Region,
};

type Test = Result<(), ConversionError>;

fn poly<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(Q::from_integer))
}

fn count(distinct: usize, with_multiplicity: usize) -> RealRootCount {
    RealRootCount {
        distinct,
        with_multiplicity,
    }
}

// Check all returned regions against independent known roots, including
// whether each shared endpoint belongs to either adjacent region.
fn coverage(report: &RealRootIsolation, counter: &RealRootCounter, roots: &[(Q, usize)]) {
    let mut hits = vec![0; roots.len()];
    let mut previous = None;
    for region in &report.regions {
        let bounds = region.bounds();
        if let Some(end) = previous {
            assert!(match (end, bounds.0) {
                (Included(a), Included(b)) => a < b,
                (Included(a) | Excluded(a), Included(b) | Excluded(b)) => a <= b,
                _ => false,
            });
        }
        previous = Some(bounds.1);
        let mut expected = count(0, 0);
        for (i, (x, m)) in roots.iter().enumerate() {
            if <_ as RangeBounds<Q>>::contains(&bounds, x) {
                hits[i] += 1;
                expected.distinct += 1;
                expected.with_multiplicity += m;
            }
        }
        assert!(expected.distinct > 0);
        assert_eq!(region.count(), expected);
        assert_eq!(counter.count(bounds), expected);
    }
    assert_eq!(hits, vec![1; roots.len()]);
    assert_eq!(
        report.count,
        count(roots.len(), roots.iter().map(|(_, m)| m).sum())
    );
}

#[test]
fn endpoints_and_budget_preserve_every_multiplicity() -> Test {
    let roots = [
        (-Q::ONE, 2),
        (Q::new(-1, 3)?, 1),
        (Q::ZERO, 4),
        (Q::new(2, 3)?, 2),
        (Q::ONE, 3),
    ];
    let mut p = poly([-1, 0, -2]); // no real roots
    for (r, m) in &roots {
        for _ in 0..*m {
            p *= &P::new([Q::ONE, -r]);
        }
    }
    let counter = p.real_root_counter().unwrap();
    let domain = -Q::ONE..=Q::ONE;
    let width = Q::new(1, 32)?;
    for limit in 0..=14 {
        let report = counter.isolate(domain.clone(), &width, limit)?;
        coverage(&report, &counter, &roots);
        assert!(report.splits <= limit);
        if !report.is_complete() {
            assert_eq!(report.splits, limit);
        }
        match limit {
            0 => {
                assert_eq!(report.regions.len(), 3);
                assert_eq!(
                    report.regions[1],
                    Region::Unresolved {
                        lower: -Q::ONE,
                        upper: Q::ONE,
                        count: count(3, 7)
                    }
                );
            }
            1 => {
                assert_eq!(report.regions.len(), 5);
                assert_eq!(
                    report.regions[2],
                    Region::Exact {
                        root: Q::ZERO,
                        multiplicity: 4
                    }
                );
            }
            14 => {
                assert!(report.is_complete());
                assert_eq!(report, p.isolate_real_roots(domain.clone(), &width, limit)?);
            }
            _ => {}
        }
    }
    Ok(())
}

#[test]
fn even_irrational_roots_meet_the_width_target() -> Test {
    let a = poly([1, 0, -2]);
    let b = poly([1, 0, -3]);
    let p = &a * &a * &a * &a * &b * &b;
    let width = Q::from_integer(10).checked_powi(-30)?;
    let report = p.isolate_real_roots(Q::from_integer(-2)..=Q::from_integer(2), &width, 512)?;
    assert!(report.is_complete());
    assert_eq!(report.count, count(4, 12));
    assert_eq!(report.regions.len(), 4);
    for (i, region) in report.regions.iter().enumerate() {
        let Region::Isolated {
            lower,
            upper,
            multiplicity,
        } = region
        else {
            panic!()
        };
        let (square, m) = [(3, 2), (2, 4), (2, 4), (3, 2)][i];
        assert_eq!(*multiplicity, m);
        assert!(upper - lower <= width);
        let d = Q::from_integer(square);
        let (near, far) = if i < 2 {
            (upper, lower)
        } else {
            (lower, upper)
        };
        assert!(near * near < d && d < far * far);
    }
    Ok(())
}

#[test]
fn narrow_cluster_survives_partial_refinement() -> Test {
    let step = Q::from_integer(10).checked_powi(-120)?;
    let width = &step * Q::new(1, 10)?;
    let roots = [
        (Q::ONE, 1),
        (Q::ONE + &step, 2),
        (Q::ONE + &step + &step, 1),
    ];
    let mut p = poly([1]);
    for (x, m) in &roots {
        for _ in 0..*m {
            p *= &P::new([Q::ONE, -x]);
        }
    }
    let counter = p.real_root_counter().unwrap();
    let domain = Q::ZERO..=Q::from_integer(2);
    let coarse = counter.isolate(domain.clone(), &width, 12)?;
    assert!(!coarse.is_complete());
    assert_eq!(coarse.regions[1].count(), count(2, 3));
    coverage(&coarse, &counter, &roots);
    let fine = counter.isolate(domain, &width, 512)?;
    assert!(fine.is_complete());
    coverage(&fine, &counter, &roots);
    Ok(())
}

#[test]
fn squared_wilkinson_with_exact_midpoints() -> Test {
    let p = (1..=20).fold(poly([1]), |p, k| p * poly([1, -k]));
    let counter = (&p * &p).real_root_counter().unwrap();
    let report = counter.isolate(Q::ZERO..=Q::from_integer(32), &Q::ZERO, 32)?;
    assert!(report.is_complete());
    assert_eq!(report.count, count(20, 40));
    let roots: Vec<_> = (1..=20).map(|i| (Q::from_integer(i), 2)).collect();
    coverage(&report, &counter, &roots);
    assert!(report.regions.iter().all(|r| matches!(
        r,
        Region::Exact {
            multiplicity: 2,
            ..
        }
    )));
    Ok(())
}

#[test]
fn singleton_width_and_input_checks() -> Test {
    let p = poly([1, -2, 1]);
    let counter = p.real_root_counter().unwrap();
    let report = counter.isolate(Q::ONE..=Q::ONE, &Q::ZERO, 0)?;
    assert!(report.is_complete());
    assert_eq!(report.splits, 0);
    assert_eq!(
        report.regions,
        [Region::Exact {
            root: Q::ONE,
            multiplicity: 2
        }]
    );
    let empty = counter.isolate(Q::ZERO..=Q::ZERO, &Q::ZERO, 0)?;
    assert!(empty.is_complete() && empty.regions.is_empty());
    let domain = Q::ZERO..=Q::from_integer(2);
    let constant = poly([-1]).isolate_real_roots(domain.clone(), &Q::ZERO, u32::MAX)?;
    assert_eq!(empty, constant);
    let wide = counter.isolate(domain.clone(), &Q::from_integer(2), 0)?;
    assert!(wide.is_complete());
    assert!(matches!(
        wide.regions[0],
        Region::Isolated {
            multiplicity: 2,
            ..
        }
    ));
    let unresolved = counter.isolate(domain.clone(), &Q::ZERO, 0)?;
    assert!(!unresolved.is_complete());
    assert_eq!(unresolved.count, count(1, 2));
    assert_eq!(
        counter.isolate(domain.clone(), &-Q::ONE, 1),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        counter.isolate(Q::ONE..=Q::ZERO, &Q::ONE, 1),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        P::ZERO.isolate_real_roots(domain, &Q::ONE, 1),
        Err(ConversionError::Invalid)
    );
    Ok(())
}

#[test]
fn cauchy_radius_and_all_real_roots() -> Test {
    let a = P::new([Q::new(-3, 7)?, Q::new(17, 7)?]);
    let b = poly([1, 20]);
    let p = a * &b * &b * poly([1, 0, 1]);
    let counter = p.real_root_counter().unwrap();
    let roots = [(Q::from_integer(-20), 2), (Q::new(17, 3)?, 1)];
    for limit in [0, 1, 4, 128] {
        let report = p.isolate_all_real_roots(&Q::new(1, 64)?, limit)?;
        assert_eq!(report.count, counter.count(..));
        coverage(&report, &counter, &roots);
        if limit == 128 {
            assert!(report.is_complete());
        }
    }
    let huge = Q::from_integer(10).checked_powi(200)?;
    let linear = P::new([Q::new(-1, 7)?, &huge * Q::new(1, 7)?]);
    let coarse = linear.isolate_all_real_roots(&Q::ONE, 0)?;
    let radius = huge + Q::ONE;
    assert_eq!(
        coarse.regions,
        [Region::Unresolved {
            lower: -&radius,
            upper: radius,
            count: count(1, 1)
        }]
    );
    assert!(
        poly([1, 0, 1])
            .isolate_all_real_roots(&Q::ZERO, 0)?
            .regions
            .is_empty()
    );
    assert!(poly([3]).isolate_all_real_roots(&Q::ZERO, 0)?.is_complete());
    assert!(
        poly([1, 0, 0])
            .isolate_all_real_roots(&Q::ZERO, 1)?
            .is_complete()
    );
    assert_eq!(
        p.isolate_all_real_roots(&-Q::ONE, 0),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        P::ZERO.isolate_all_real_roots(&Q::ZERO, 0),
        Err(ConversionError::Invalid)
    );
    Ok(())
}
