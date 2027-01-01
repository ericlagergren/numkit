//! Counts after root squaring against prescribed Gaussian roots.
use super::{Complex, D, P, RealError, Test, point, rect};

fn origin() -> Complex<D> {
    Complex::new(D::ZERO, D::ZERO)
}

#[test]
fn strict_improvements_inside_and_outside() -> Test {
    let center = origin();
    // Roots 0.6 and 0.7. After one squaring their sum and product
    // still add to more than one.
    let inside = P::new(&[
        point(1, 0)?,
        rect("-1.3", "0", "0", "0")?,
        rect("0.42", "0", "0", "0")?,
    ])?;
    let outside = P::new(&[point(1, 0)?, point(1, 0)?, point(2, 0)?])?;
    for (f, count) in [(inside, 2), (outside, 0)] {
        assert_eq!(f.count_roots_in_disk_at(&center, &D::ONE, 24)?, None);
        for steps in 0..=2 {
            let answer = f.count_roots_with_graeffe_at(&center, &D::ONE, steps, 24)?;
            assert_eq!(answer, (steps == 2).then_some(count));
        }
    }
    Ok(())
}

#[test]
fn shifted_disks_with_exact_boundary_and_prescribed_roots() -> Test {
    let offsets = [
        (0, 0),
        (6, 0),
        (0, 7),
        (-9, 0),
        (0, -11),
        (12, 0),
        (-10, 0),
        (6, 8),
    ];
    let radius = D::from(10);
    for (x, y) in [(0, 0), (1, -2), (-3, 5)] {
        let center = Complex::new(D::from(x), D::from(y));
        for (a, b) in offsets {
            for (c, d) in offsets {
                let (u, v, w, t) = (x + a, y + b, x + c, y + d);
                let f = P::new(&[
                    point(1, 0)?,
                    point(-u - w, -v - t)?,
                    point(u * w - v * t, u * t + v * w)?,
                ])?;
                let norms = [a * a + b * b, c * c + d * d];
                let expected = if norms.contains(&100) {
                    None
                } else {
                    Some(norms.iter().filter(|&&n| n < 100).count())
                };
                let found = f.count_roots_with_graeffe_at(&center, &radius, 8, 32)?;
                assert_eq!(found, expected, "offsets ({a},{b}), ({c},{d})");
            }
        }
    }
    Ok(())
}

#[test]
fn collisions_and_repeated_zeros() -> Test {
    let c = origin();
    // (z² − 0.81)² has two double roots that collide after squaring.
    let f = P::new(&[
        point(1, 0)?,
        point(0, 0)?,
        rect("-1.62", "0", "0", "0")?,
        point(0, 0)?,
        rect("0.6561", "0", "0", "0")?,
    ])?;
    assert_eq!(f.count_roots_in_disk_at(&c, &D::ONE, 24)?, None);
    let found = f.count_roots_with_graeffe_at(&c, &D::ONE, 8, 24)?;
    assert_eq!(found, Some(4));

    // z^(n−2) (z−0.5) (z+2) covers both parities up to degree 64.
    for n in [63, 64] {
        let mut terms = vec![point(0, 0)?; n + 1];
        terms[0] = point(1, 0)?;
        terms[1] = rect("1.5", "0", "0", "0")?;
        terms[2] = point(-1, 0)?;
        let high = P::new(&terms)?;
        assert_eq!(high.count_roots_in_disk_at(&c, &D::ONE, 24)?, None);
        let count = high.count_roots_with_graeffe_at(&c, &D::ONE, 1, 24)?;
        assert_eq!(count, Some(n - 1));
    }
    Ok(())
}

#[test]
fn uncertain_degree_boundary_and_zero_family() -> Test {
    let c = origin();
    // This family has degree two or three. One transformed linear
    // coefficient has magnitude 4.25 and dominates uniformly.
    let a = rect("0", "0.001", "0", "0.001")?;
    let f = P::new(&[
        a.clone(),
        point(1, 0)?,
        rect("1.5", "0", "0", "0")?,
        point(-1, 0)?,
    ])?;
    assert_eq!(f.count_roots_in_disk_at(&c, &D::ONE, 24)?, None);
    let count = f.count_roots_with_graeffe_at(&c, &D::ONE, 1, 24)?;
    assert_eq!(count, Some(1));

    let boundary = P::new(&[point(1, 0)?, rect("-1", "0.1", "0", "0")?])?;
    let maybe_zero = P::new(&[a.clone(), a])?;
    for p in [maybe_zero, P::new(&[])?, boundary] {
        assert_eq!(p.count_roots_with_graeffe_at(&c, &D::ONE, 8, 16)?, None);
    }
    Ok(())
}

#[test]
fn zero_budget_and_invalid_inputs() -> Test {
    let c = origin();
    let f = P::new(&[point(1, 0)?])?;
    let zero = f.count_roots_with_graeffe_at(&c, &D::ONE, 0, 8)?;
    assert_eq!(zero, Some(0));
    for (steps, p) in [(9, 8), (usize::MAX, 8), (0, 0), (1, usize::MAX)] {
        let answer = f.count_roots_with_graeffe_at(&c, &D::ONE, steps, p);
        assert_eq!(answer, Err(RealError::Limit));
    }
    for r in [D::ZERO, -D::ONE, D::INFINITY, D::NAN] {
        let answer = f.count_roots_with_graeffe_at(&c, &r, 8, 8);
        assert_eq!(answer, Err(RealError::Domain));
    }
    let bad = Complex::new(D::ZERO, D::NAN);
    let answer = f.count_roots_with_graeffe_at(&bad, &D::ONE, 8, 16);
    assert_eq!(answer, Err(RealError::Domain));
    Ok(())
}
