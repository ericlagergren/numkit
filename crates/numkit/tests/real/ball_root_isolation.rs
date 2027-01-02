//! Exact real roots checked against family certificates at different budgets.
use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT,
    real::{BallPolynomial as P, BallRootIsolation, Bounds, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn poly(coefficients: &[i32]) -> Test<P> {
    Ok(P::new(
        &coefficients
            .iter()
            .copied()
            .map(point)
            .collect::<Test<Vec<_>>>()?,
    )?)
}

fn geometry(report: &BallRootIsolation, domain: &Bounds, budget: u32) {
    assert!(report.visited <= budget);
    if report.exhausted {
        assert_eq!(report.visited, budget);
        assert!(!report.is_complete());
    }
    for list in [&report.simple, &report.unresolved] {
        for pair in list.windows(2) {
            assert!(pair[0].as_bounds().1 < pair[1].as_bounds().0);
        }
        for x in list {
            assert!(domain.encloses(x.clone()));
        }
    }
    for x in &report.simple {
        for y in &report.unresolved {
            assert!(x.clone().intersection(y.clone()).is_none());
        }
    }
}

#[test]
fn exact_root_brackets_and_multiplicities() -> Test {
    let mut checked = 0;
    for row in include_str!("ball_root_isolation.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let mut next = || fields.next().ok_or("missing field");
        let domain = Bounds::new(next()?.parse()?, next()?.parse()?)?;
        let parts = next()?.split(',');
        let mut input = Vec::new();
        for field in parts {
            let (mid, r) = field.split_once(':').ok_or("invalid ball")?;
            input.push(Ball::new(mid.parse()?, r.parse()?)?);
        }
        let sample = next()?.split(',').collect::<Vec<_>>();
        assert_eq!(sample.len(), input.len());
        for (value, c) in sample.iter().zip(&input) {
            assert!(c.contains(&value.parse()?));
        }
        let p = P::new(&input)?;
        let mut roots = Vec::new();
        for root in fields {
            let mut parts = root.split(':');
            let a = parts.next().ok_or("root lo")?.parse()?;
            let b = parts.next().ok_or("root hi")?.parse()?;
            let mult = parts.next().ok_or("multiplicity")?.parse::<usize>()?;
            roots.push((Bounds::new(a, b)?, mult));
        }
        for (digits, budget) in [(1, 2), (1, 11), (12, 5), (28, 96)] {
            let result = p.isolate_roots_at(&domain, digits, budget)?;
            geometry(&result, &domain, budget);
            for (root, mult) in &roots {
                let simple = result
                    .simple
                    .iter()
                    .filter(|x| x.encloses(root.clone()))
                    .count();
                let unresolved = result
                    .unresolved
                    .iter()
                    .filter(|x| x.encloses(root.clone()))
                    .count();
                assert_eq!(simple + unresolved, 1, "{row} at {digits} digits");
                if *mult > 1 {
                    assert_eq!(simple, 0);
                }
            }
            for x in &result.simple {
                assert_eq!(
                    roots
                        .iter()
                        .filter(|(r, m)| *m == 1 && x.encloses(r.clone()))
                        .count(),
                    1,
                    "{row}"
                );
            }
            if digits == 28 && roots.iter().all(|(_, m)| *m == 1) {
                assert!(result.is_complete(), "{row}: {result:?}");
                assert_eq!(result.simple.len(), roots.len());
            }
            checked += 1;
        }
    }
    assert_eq!(checked, 112);
    Ok(())
}

#[test]
fn budget_preserves_both_children_and_completed_siblings() -> Test {
    let p = poly(&[1, 0, -1])?;
    let domain = Bounds::new(D::from(-2), D::from(2))?;
    for (budget, count, pending) in [(0, 0, 1), (1, 0, 2), (2, 1, 1), (3, 2, 0)] {
        let report = p.isolate_roots_at(&domain, 12, budget)?;
        geometry(&report, &domain, budget);
        assert_eq!(report.visited, budget);
        assert_eq!(report.exhausted, budget < 3);
        assert_eq!(report.simple.len(), count);
        assert_eq!(report.unresolved.len(), pending);
        for root in [-D::ONE, D::ONE] {
            assert!(
                report
                    .simple
                    .iter()
                    .chain(&report.unresolved)
                    .any(|x| x.contains(root.clone()))
            );
        }
    }
    Ok(())
}

#[test]
fn endpoints_singletons_and_weak_brackets() -> Test {
    let unit = Bounds::new(-D::ONE, D::ONE)?;
    let square = poly(&[1, 0, -1])?;
    let left = Bounds::singleton(-D::ONE)?;
    let right = Bounds::singleton(D::ONE)?;
    let roots = square.isolate_roots_at(&unit, 16, 12)?;
    assert!(roots.is_complete());
    assert_eq!(roots.simple, [left.clone(), right.clone()]);
    for single in [&left, &right] {
        let one = square.isolate_roots_at(single, 8, 1)?;
        assert_eq!(one.simple, core::slice::from_ref(single));
        assert!(one.is_complete());
    }
    let zero = Bounds::singleton(D::ZERO)?;
    let absent = square.isolate_roots_at(&zero, 1, 1)?;
    assert!(absent.simple.is_empty() && absent.is_complete());
    let multiple = poly(&[1, 0, 0])?.isolate_roots_at(&zero, 8, 1)?;
    assert_eq!(multiple.unresolved, core::slice::from_ref(&zero));
    assert!(!multiple.exhausted);
    // For ±x + [−1,1] the endpoint ranges include zero. Every
    // polynomial still has a single simple root in [−1,1].
    for slope in [-1, 1] {
        let p = P::new(&[point(slope)?, Ball::new(D::ZERO, D::ONE)?])?;
        let all = p.isolate_roots_at(&unit, 8, 1)?;
        assert!(all.is_complete());
        assert_eq!(all.simple, core::slice::from_ref(&unit));
        let some = p.isolate_roots_at(&zero, 8, 1)?;
        assert_eq!(some.unresolved, core::slice::from_ref(&zero));
        assert!(some.simple.is_empty());
    }
    Ok(())
}

#[test]
fn extreme_exponent_gap_preserves_brackets_and_candidates() -> Test {
    // A bounded midpoint calculation may stall or permit contraction.
    // Either way the sign bracket certifies x = 0. A perturbation
    // can move the root outside the domain, so that case is undecided.
    let a = D::from_parts(true, 1u8.into(), MAX_EXPONENT - 1)?;
    let b = D::from_parts(false, 1u8.into(), 1 - MAX_EXPONENT)?;
    let domain = Bounds::new(a, b)?;
    let line = poly(&[1, 0])?;
    let result = line.isolate_roots_at(&domain, 16, 1)?;
    assert!(result.is_complete());
    geometry(&result, &domain, 1);
    assert_eq!(result.simple.len(), 1);
    assert!(result.simple[0].contains_zero());
    let family = P::new(&[point(1)?, Ball::new(D::ZERO, D::ONE)?])?;
    let result = family.isolate_roots_at(&domain, 16, 1)?;
    assert!(result.simple.is_empty());
    geometry(&result, &domain, 1);
    assert_eq!(result.unresolved.len(), 1);
    // For x + c with |c| <= 1 every point in [-1, b] is a possible root.
    let possible = Bounds::new(-D::ONE, domain.as_bounds().1.clone())?;
    assert!(result.unresolved[0].encloses(possible));
    Ok(())
}

#[test]
fn zero_family_impossible_split_and_arithmetic_limits() -> Test {
    let unit = Bounds::new(-D::ONE, D::ONE)?;
    for p in [
        poly(&[])?,
        P::new(&[Ball::new(D::ZERO, D::ONE)?, point(0)?])?,
    ] {
        let result = p.isolate_roots_at(&unit, 12, 100)?;
        assert!(result.simple.is_empty());
        assert_eq!(result.unresolved, core::slice::from_ref(&unit));
        assert!(!result.exhausted);
        assert_eq!(result.visited, 1);
    }
    // No interior decimal midpoint at one working digit.
    let narrow = Bounds::new(D::ONE, D::new(100001, 5))?;
    let repeated = poly(&[1, -2, 1])?.isolate_roots_at(&narrow, 1, 10)?;
    assert_eq!(repeated.unresolved, [narrow]);
    assert_eq!(repeated.visited, 1);
    assert!(!repeated.exhausted);
    let large = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let extreme = Bounds::new(-&large, large)?;
    let overflow = poly(&[1, 0, -1])?.isolate_roots_at(&extreme, 8, 12)?;
    assert_eq!(overflow.unresolved, [extreme]);
    assert!(!overflow.exhausted);
    let p = poly(&[1, 0])?;
    for digits in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(p.isolate_roots_at(&unit, digits, 0), Err(RealError::Limit));
    }
    assert_eq!(
        p.isolate_roots_at(&unit, 4097, 1)?.simple,
        [Bounds::singleton(D::ZERO)?]
    );
    Ok(())
}
