//! Verify all faces against every site by independent integer determinants.
use std::collections::BTreeSet;

use num_bigint::BigInt;
use numkit_geometry::{Delaunay, DelaunayError, Point, delaunay};

mod common;
use common::{det, integer, norm};

fn check(points: &[Point]) -> Result<Delaunay, DelaunayError> {
    let result = delaunay(points, usize::MAX)?;
    let grid: Vec<_> = points.iter().map(|p| p.map(integer)).collect();
    let unique: BTreeSet<_> = (0..grid.len())
        .filter(|&i| !grid[..i].contains(&grid[i]))
        .collect();
    let n = unique.len();
    assert!(result.flips <= n * n.saturating_sub(1) / 2);
    let zero = BigInt::from(0);
    if result.triangles.is_empty() {
        let mut sites = unique.iter();
        if let (Some(&a), Some(&b)) = (sites.next(), sites.next()) {
            for &i in sites {
                assert_eq!(det(&grid[a], &grid[b], &grid[i]), zero);
            }
        }
        assert_eq!(result.flips, 0);
        return Ok(result);
    }

    let lifts: Vec<_> = grid.iter().map(norm).collect();
    let mut directed = BTreeSet::new();
    let mut used = BTreeSet::new();
    let mut previous = None;
    let mut total = BigInt::from(0);
    for &[a, b, c] in &result.triangles {
        let key = [a, b, c].map(|i| &grid[i]);
        let [u, v, w] = key;
        assert!(u < v && u < w && previous.is_none_or(|old| old < key));
        previous = Some(key);
        let area = det(u, v, w);
        assert!(area > zero);
        for &i in &unique {
            if [a, b, c].contains(&i) {
                continue;
            }
            // Expand the unshifted four-by-four determinant along its
            // third column. A tie is allowed on the circumcircle.
            let s = &grid[i];
            let circle = &lifts[a] * det(v, w, s) - &lifts[b] * det(u, w, s)
                + &lifts[c] * det(u, v, s)
                - &lifts[i] * &area;
            assert!(circle <= zero, "{i} inside [{a}, {b}, {c}]");
        }
        total += area;
        used.extend([a, b, c]);
        for edge in [(a, b), (b, c), (c, a)] {
            assert!(directed.insert(edge));
        }
    }
    assert_eq!(used, unique);
    // Every unpaired half-edge supports the convex hull. Check the Euler
    // count and the total doubled area by the shoelace formula.
    let mut boundary = BTreeSet::new();
    let mut polygon = BigInt::from(0);
    for &(a, b) in &directed {
        if !directed.contains(&(b, a)) {
            assert!(boundary.insert(a));
            assert!(grid.iter().all(|p| det(&grid[a], &grid[b], p) >= zero));
            polygon += &grid[a][0] * &grid[b][1] - &grid[a][1] * &grid[b][0];
        }
    }
    assert_eq!(total, polygon);
    assert_eq!(result.triangles.len() + boundary.len() + 2, 2 * n);
    Ok(result)
}

#[test]
fn collinear_prefix_and_hull_extension() -> Result<(), DelaunayError> {
    let line = [[0.0, 0.0], [-0.0, -0.0], [0.0, 1.0], [0.0, 2.0], [0.0, 3.0]];
    for i in 0..=line.len() {
        assert!(check(&line[..i])?.triangles.is_empty());
    }
    let mut points = line.to_vec();
    points.extend([[1.0, 0.0], [1.0, 3.0], [2.0, 0.0], [2.0, 3.0]]);
    for i in line.len() + 1..=points.len() {
        check(&points[..i])?;
    }
    let edge = [[0, 0], [1, 0], [2, 0], [3, 0], [3, 1], [3, 2], [3, 3]].map(|p| p.map(f64::from));
    assert_eq!(check(&edge)?.triangles.len(), 5);
    Ok(())
}

#[test]
fn tie_and_one_ulp_perturbations() -> Result<(), DelaunayError> {
    let mut square = [[0.0, 0.0], [1.0, -0.0], [1.0, 1.0], [0.0, 1.0]];
    let tied = check(&square)?;
    assert_eq!(tied.triangles, [[0, 1, 3], [3, 1, 2]]);
    assert_eq!(tied.flips, 0);
    square[3][1] = 1.0_f64.next_down();
    assert_eq!(check(&square)?, tied);
    square[3][1] = 1.0_f64.next_up();
    assert_eq!(
        delaunay(&square, 0),
        Err(DelaunayError::FlipLimit { flips: 0 })
    );
    let changed = check(&square)?;
    assert_eq!(changed.triangles, [[0, 1, 2], [0, 2, 3]]);
    assert_eq!(changed.flips, 1);
    assert_eq!(delaunay(&square, 1)?, changed);
    Ok(())
}

#[test]
fn cocircular_permutations_and_duplicates() -> Result<(), DelaunayError> {
    let circle = [
        [5, 0],
        [4, 3],
        [3, 4],
        [0, 5],
        [-3, 4],
        [-4, 3],
        [-5, 0],
        [-4, -3],
        [-3, -4],
        [0, -5],
        [3, -4],
        [4, -3],
    ]
    .map(|p| p.map(f64::from));
    let reference = check(&circle)?;
    assert_eq!(reference.triangles.len(), 10);
    assert_eq!(reference.flips, 0);
    for start in 0..circle.len() {
        for step in [1, circle.len() - 1] {
            let order: Vec<_> = (0..circle.len())
                .map(|i| (start + i * step) % circle.len())
                .collect();
            let points: Vec<_> = order.iter().flat_map(|&i| [circle[i], circle[i]]).collect();
            let actual = delaunay(&points, 0)?;
            let remapped: Vec<_> = actual
                .triangles
                .iter()
                .map(|t| {
                    t.map(|i| {
                        assert_eq!(i % 2, 0);
                        order[i / 2]
                    })
                })
                .collect();
            assert_eq!(remapped, reference.triangles);
        }
    }
    Ok(())
}

#[test]
fn all_small_grid_subsets() -> Result<(), DelaunayError> {
    let grid = [
        [0, 0],
        [1, 1],
        [-1, -1],
        [-1, 0],
        [1, -1],
        [0, 1],
        [-1, 1],
        [0, -1],
        [1, 0],
    ];
    // Reference counts from checking every pair of faces after each flip.
    let mut histogram = [0; 3];
    for mask in 0..512 {
        let points: Vec<_> = grid
            .iter()
            .enumerate()
            .filter(|(i, _)| mask & (1 << i) != 0)
            .map(|(_, p)| p.map(f64::from))
            .collect();
        histogram[check(&points)?.flips] += 1;
    }
    assert_eq!(histogram, [335, 148, 29]);
    Ok(())
}

#[test]
fn extreme_scales() -> Result<(), DelaunayError> {
    let tiny = f64::from_bits(1);
    let large = f64::MAX;
    for r in [tiny, large] {
        check(&[[r, 0.0], [0.0, r], [-r, 0.0], [0.0, -r], [0.0, -0.0]])?;
    }
    check(&[
        [-large, -large],
        [large, -large],
        [large, large],
        [-large, large],
        [-tiny, tiny],
        [tiny, tiny],
        [0.0, -tiny],
    ])?;
    Ok(())
}

#[test]
fn work_limits_and_invalid_inputs() -> Result<(), DelaunayError> {
    let points: Vec<_> = (0..128)
        .map(|i| [f64::from(i), f64::from(i * i % 137)])
        .collect();
    let reference = check(&points)?;
    assert_eq!(reference.triangles.len(), 246);
    assert_eq!(reference.flips, 422);
    assert_eq!(
        delaunay(&points, 421),
        Err(DelaunayError::FlipLimit { flips: 421 })
    );
    assert_eq!(delaunay(&points, 422)?, reference);
    assert!(delaunay(&[[0.0; 2]; 200], 10_000)?.triangles.is_empty());
    assert!(delaunay(&[], 8193)?.triangles.is_empty());
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(delaunay(&[[bad, 0.0]], 0), Err(DelaunayError::NonFinite));
        assert_eq!(
            delaunay(&[[0.0, bad]; 129], 0),
            Err(DelaunayError::NonFinite)
        );
    }
    Ok(())
}

#[test]
fn large_point_sets_and_high_flip_budgets() -> Result<(), DelaunayError> {
    // 250 distinct points in general position, plus duplicates.
    let mut modular: Vec<Point> = (0..250)
        .map(|i| [f64::from(i), f64::from((i * i * 7 + i * 3) % 251)])
        .collect();
    let expected_modular = check(&modular)?;
    assert!(expected_modular.flips > 422);
    assert_eq!(delaunay(&modular, 10_000)?, expected_modular);
    modular.extend_from_within(..20);
    assert_eq!(check(&modular)?.triangles, expected_modular.triangles);

    // 15x15 = 225 grid points, both exact and perturbed by 1 ULP on interior rows.
    let mut grid = Vec::with_capacity(225);
    for x in 0..15 {
        for y in 0..15 {
            grid.push([f64::from(x), f64::from(y)]);
        }
    }
    check(&grid)?;
    for (idx, p) in grid.iter_mut().enumerate() {
        if idx % 3 == 1 {
            p[0] = p[0].next_up();
            p[1] = p[1].next_down();
        }
    }
    check(&grid)?;

    // 256 exact integer lattice points on x^2 + y^2 = 48_612_265 (5*13*17*29*37*41).
    let factors: [(i64, i64); 6] = [(2, 1), (3, 2), (4, 1), (5, 2), (6, 1), (5, 4)];
    let mut sums = vec![(1_i64, 0_i64)];
    for (a, b) in factors {
        let mut next = Vec::with_capacity(sums.len() * 2);
        for &(x, y) in &sums {
            next.push((x * a - y * b, x * b + y * a));
            next.push((x * a + y * b, y * a - x * b));
        }
        sums = next;
    }
    let mut circle = Vec::with_capacity(256);
    for &(x, y) in &sums {
        for (rx, ry) in [(x, y), (-x, -y), (-y, x), (y, -x)] {
            circle.push([rx as f64, ry as f64]);
        }
    }
    let cocircular = check(&circle)?;
    assert_eq!(cocircular.flips, 0);
    assert_eq!(cocircular.triangles.len(), 254);

    // 280 points on a pair of parabolic arcs requiring > 8192 flips.
    let mut arcs = Vec::with_capacity(280);
    for i in 0..140 {
        let x = f64::from(i) - 70.0;
        arcs.push([x, x * x]);
        arcs.push([x + 0.5, -(x * x) - 10_000.0]);
    }
    let mesh = check(&arcs)?;
    assert!(mesh.flips > 8_192);
    assert_eq!(
        delaunay(&arcs, mesh.flips - 1),
        Err(DelaunayError::FlipLimit {
            flips: mesh.flips - 1
        })
    );
    assert_eq!(delaunay(&arcs, mesh.flips)?, mesh);
    Ok(())
}
