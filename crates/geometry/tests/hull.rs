//! Independently wrap the vertices by exact determinants and distances.
use num_bigint::BigInt;
use numkit_geometry::{
    ConversionError, HullPolicy,
    HullPolicy::{Boundary, Vertices},
    Point, convex_hull,
};

mod common;
use common::{Pair, det, integer, norm};

fn distance(a: &Pair, b: &Pair) -> BigInt {
    norm(&[&a[0] - &b[0], &a[1] - &b[1]])
}

fn gift_wrap(points: &[Point], policy: HullPolicy) -> Vec<usize> {
    let grid: Vec<_> = points.iter().map(|p| p.map(integer)).collect();
    let ids: Vec<_> = (0..grid.len())
        .filter(|&i| !grid[..i].contains(&grid[i]))
        .collect();
    if ids.len() < 2 {
        return ids;
    }
    let mut start = ids[0];
    for &i in &ids[1..] {
        if grid[i] < grid[start] {
            start = i;
        }
    }
    let mut path = Vec::new();
    let mut a = start;
    let zero = BigInt::from(0);
    loop {
        path.push(a);
        assert!(path.len() <= ids.len());
        let mut b = if ids[0] == a { ids[1] } else { ids[0] };
        for &i in &ids {
            let turn = det(&grid[a], &grid[b], &grid[i]);
            if turn < zero
                || turn == zero && distance(&grid[a], &grid[i]) > distance(&grid[a], &grid[b])
            {
                b = i;
            }
        }
        if b == start && path.len() == ids.len() {
            break;
        }
        if policy == Boundary {
            let mut edge: Vec<_> = ids
                .iter()
                .copied()
                .filter(|&i| i != a && i != b && det(&grid[a], &grid[b], &grid[i]) == zero)
                .collect();
            edge.sort_by_cached_key(|&i| distance(&grid[a], &grid[i]));
            path.extend(edge);
        }
        if b == start {
            break;
        }
        a = b;
    }
    path
}

fn verify(points: &[Point]) {
    for policy in [Vertices, Boundary] {
        let reference = gift_wrap(points, policy);
        assert_eq!(
            convex_hull(points, policy),
            Ok(reference),
            "{policy:?}: {points:?}"
        );
    }
}

#[test]
fn small_and_collinear() {
    for policy in [Vertices, Boundary] {
        assert_eq!(convex_hull(&[], policy), Ok(vec![]));
        assert_eq!(convex_hull(&[[4.0, 2.0]], policy), Ok(vec![0]));
        assert_eq!(convex_hull(&[[4.0, 2.0], [4.0, 2.0]], policy), Ok(vec![0]));
        assert_eq!(
            convex_hull(&[[4.0, 2.0], [4.0, 1.0]], policy),
            Ok(vec![1, 0])
        );
    }
    let line = [[0.0, 3.0], [-1.0, 4.0], [2.0, 1.0], [2.0, 1.0], [1.0, 2.0]];
    assert_eq!(convex_hull(&line, Vertices), Ok(vec![1, 2]));
    assert_eq!(convex_hull(&line, Boundary), Ok(vec![1, 0, 4, 2]));
    verify(&line);
    verify(&[[1.0, 4.0], [1.0, -1.0], [1.0, 2.0], [1.0, 7.0]]);
}

#[test]
fn first_numeric_duplicate_on_each_axis() {
    let points = [
        [1.0, 1.0],
        [-0.0, 0.0],
        [1.0, -0.0],
        [0.0, 1.0],
        [0.0, -0.0],
        [1.0, 0.0],
        [-0.0, 1.0],
        [-0.0, -0.0],
        [0.0, 0.0],
        [0.5, 0.5],
        [0.5, 0.0],
        [0.5, -0.0],
    ];
    assert_eq!(convex_hull(&points, Vertices), Ok(vec![1, 2, 0, 3]));
    assert_eq!(convex_hull(&points, Boundary), Ok(vec![1, 10, 2, 0, 3]));
    verify(&points);
}

#[test]
fn repeated_straight_edges() {
    let mut cloud = vec![[0.0, 0.0]];
    for k in (-16..=16).rev() {
        let x = f64::from(k);
        cloud.extend([[x, 16.0], [16.0, x], [x, -16.0], [-16.0, x], [x, x]]);
    }
    let corners = convex_hull(&cloud, Vertices);
    let boundary = convex_hull(&cloud, Boundary);
    assert_eq!(corners.as_ref().map(Vec::len), Ok(4));
    assert_eq!(boundary.as_ref().map(Vec::len), Ok(128));
    let repeated = cloud.repeat(12);
    assert_eq!(convex_hull(&repeated, Vertices), corners);
    assert_eq!(convex_hull(&repeated, Boundary), boundary);
    verify(&repeated);
}

#[test]
fn nearly_collinear_and_extreme_clouds() {
    for scale in [1.0, f64::from_bits(223 << 52), f64::from_bits(1823 << 52)] {
        let points: Vec<_> = (-12..=12)
            .map(|i| {
                let x = f64::from(i) * scale;
                let y = match i % 3 {
                    1 => x.next_up(),
                    -1 => x.next_down(),
                    _ => x,
                };
                [x, y]
            })
            .collect();
        verify(&points);
    }
    let m = f64::MAX;
    let t = f64::from_bits(1);
    verify(&[
        [m, -m],
        [-m, m],
        [t, 0.0],
        [-t, 0.0],
        [0.0, t],
        [0.0, -t],
        [0.0, 0.0],
    ]);
}

#[test]
fn integer_grid_subsets() {
    // Every subset of a three-by-three grid in a nonlexicographic order.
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
    for mask in 0..512 {
        let points: Vec<_> = grid
            .iter()
            .enumerate()
            .filter(|(i, _)| mask & (1 << i) != 0)
            .map(|(_, p)| p.map(f64::from))
            .collect();
        verify(&points);
    }
}

#[test]
fn nonfinite_before_sort_or_shortcuts() {
    for bad in [f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
        for policy in [Vertices, Boundary] {
            assert_eq!(
                convex_hull(&[[bad, 0.0]], policy),
                Err(ConversionError::NonFinite)
            );
            let points = [[1.0, 2.0], [0.0, 0.0], [0.0, 1.0], [1.0, 2.0], [0.0, bad]];
            assert_eq!(
                convex_hull(&points, policy),
                Err(ConversionError::NonFinite)
            );
        }
    }
}
