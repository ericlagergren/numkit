//! Exact eigenvalues, row radii and connected component witnesses.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{GershgorinCover, VerifiedGershgorin};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Interval<D>;
type Entry = Complex<Axis>;

fn point(n: i128) -> Axis {
    Axis::singleton(D::from(n)).unwrap()
}

fn span(lo: i128, hi: i128) -> Axis {
    Axis::new(D::from(lo), D::from(hi)).unwrap()
}

fn q(re: i128, im: i128) -> Complex<Q> {
    Complex::new(Q::from_integer(re), Q::from_integer(im))
}

fn groups(cover: &GershgorinCover, expected: &[Vec<usize>]) {
    assert_eq!(cover.components(), expected);
    let mut rows = Vec::new();
    for (k, group) in expected.iter().enumerate() {
        for &i in group {
            rows.push(i);
            for &j in expected[k + 1..].iter().flatten() {
                assert!(!cover.regions()[i].intersects(&cover.regions()[j]));
                assert!(!cover.regions()[j].intersects(&cover.regions()[i]));
            }
        }
    }
    rows.sort_unstable();
    assert_eq!(rows, (0..cover.regions().len()).collect::<Vec<_>>());
}

fn triangular(i: usize, j: usize) -> Axis {
    if i == j {
        let lo = [0, 10, 6, 11, 3, 20][i];
        span(lo, lo + 1)
    } else if j == i + 1 {
        span(-1, 1)
    } else {
        point(0)
    }
}

fn check_triangular(cover: &GershgorinCover) {
    // The path 0 → 4 → 2 has two exact contacts. The first and last
    // regions do not meet. Row 5 is isolated despite its uncertainty.
    groups(cover, &[vec![0, 2, 4], vec![1, 3], vec![5]]);
    assert!(!cover.regions()[0].intersects(&cover.regions()[2]));
    assert!(!cover.excludes_zero());
    // Every member is upper triangular. Include all diagonal corners
    // and both occurrences of the repeated eigenvalue 11.
    for mask in 0..64 {
        for (i, lo) in [0, 10, 6, 11, 3, 20].into_iter().enumerate() {
            let eigenvalue = q(lo + ((mask >> i) & 1), 0);
            assert!(cover.regions()[i].contains(&eigenvalue));
        }
    }
}

fn dense(i: usize, j: usize) -> Entry {
    if i == j {
        Complex::new(point(-3), point(-4))
    } else {
        Complex::new(span(-3, 1), span(-4, 2))
    }
}

fn check_dense(cover: &GershgorinCover) {
    // The corner with every entry −3−4i has rank one and eigenvalues
    // −12−16i, 0, 0, 0. Each off-diagonal contributes exactly 5 even
    // at one digit. Taking a single root over the row would miss 15.
    groups(cover, &[vec![0, 1, 2, 3]]);
    for region in cover.regions() {
        assert_eq!(region.diagonal_lo(), &q(-3, -4));
        assert_eq!(region.diagonal_hi(), &q(-3, -4));
        assert_eq!(region.radius(), &Q::from_integer(15));
        assert!(region.contains(&q(-12, -16)));
        assert!(region.contains(&q(0, 0)));
        assert!(!region.contains(&q(-12, -17)));
    }
}

#[cfg(feature = "ndarray")]
#[test]
fn reversed_transpose_and_dense_corner() -> Test {
    use ndarray::{Array2, s};
    let data = Array2::from_shape_fn((6, 6), |(i, j)| triangular(5 - j, i));
    let view = data.slice(s![.., ..;-1]).reversed_axes();
    let first = view.verified_gershgorin(1)?;
    check_triangular(&first);
    assert_eq!(first, view.verified_gershgorin(80)?);
    let matrix = Array2::from_shape_fn((4, 4), |(i, j)| dense(i, j));
    check_dense(&matrix.verified_gershgorin(1)?);
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn stepped_view_and_dense_corner() -> Test {
    use nalgebra::{DMatrix, Matrix4};
    let data = DMatrix::from_fn(11, 11, |i, j| {
        if i % 2 == 0 && j % 2 == 0 {
            triangular(i / 2, j / 2)
        } else {
            point(999)
        }
    });
    let view = data.view_with_steps((0, 0), (6, 6), (1, 1));
    check_triangular(&view.verified_gershgorin(8)?);
    check_dense(&Matrix4::from_fn(dense).verified_gershgorin(1)?);
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn diagonal_gaps_use_euclidean_distance_even_at_one_digit() -> Test {
    use ndarray::arr2;
    let eps = D::new(1, 60);
    for (lower, separated) in [
        (D::from(5) - &eps, false),
        (D::from(5), false),
        (D::from(5) + &eps, true),
    ] {
        let a = Entry::new(span(0, 1), span(0, 1));
        let b = Entry::new(span(4, 5), Axis::new(lower, D::from(6))?);
        let m = arr2(&[
            [a, Entry::new(span(-2, 0), point(0))],
            [Entry::new(point(0), span(0, 3)), b],
        ]);
        let cover = m.verified_gershgorin(1)?;
        // At exact contact the rectangle gaps are (3,4), and the
        // closest corners are joined by a segment of length 2+3.
        let touch = Complex::new(Q::new(11, 5)?, Q::new(13, 5)?);
        assert!(cover.regions()[0].contains(&touch));
        assert_eq!(cover.regions()[1].contains(&touch), !separated);
        if separated {
            groups(&cover, &[vec![0], vec![1]]);
        } else {
            groups(&cover, &[vec![0, 1]]);
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn precision_and_exact_row_sum() -> Test {
    use ndarray::{Array2, arr2};
    let zero = Entry::new(point(0), point(0));
    let edge = Entry::new(point(1), point(1));
    let last = Entry::new(Axis::singleton(D::new(15, 1))?, point(0));
    let m = arr2(&[[zero.clone(), edge], [zero.clone(), last]]);
    for (p, r) in [
        (1, Q::from_integer(2)),
        (2, Q::new(3, 2)?),
        (3, Q::new(142, 100)?),
    ] {
        let cover = m.verified_gershgorin(p)?;
        assert_eq!(cover.regions()[0].radius(), &r);
        assert_eq!(cover.components().len(), if p < 3 { 1 } else { 2 });
    }
    let mut m = Array2::from_elem((4, 4), zero);
    let tiny = D::new(1, 1024);
    m[(0, 1)].re = point(1);
    m[(0, 2)].im = Axis::singleton(tiny.clone())?;
    m[(0, 3)].re = point(1);
    m[(1, 2)].re = point(1);
    m[(1, 2)].im = Axis::singleton(tiny.clone())?;
    let cover = m.verified_gershgorin(1)?;
    assert_eq!(
        cover.regions()[0].radius(),
        &(Q::from_integer(2) + tiny.to_rational()?)
    );
    // The exact square 1 + 10^-2048 is just above one.
    assert_eq!(cover.regions()[1].radius(), &Q::from_integer(2));
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn conjugate_pair_and_preflight_limits() -> Test {
    use nalgebra::{DMatrix, Matrix3};
    use numkit_arrays::{SolveError, VerificationError};
    // A nonnormal two-by-two block has eigenvalues 6 ± 2i.
    let a = Matrix3::new(6, -1, 0, 4, 6, 0, 0, 0, 20).map(point);
    let cover = a.verified_gershgorin(8)?;
    groups(&cover, &[vec![0, 1], vec![2]]);
    assert!(cover.excludes_zero());
    for im in [-2, 2] {
        assert!(cover.regions()[1].contains(&q(6, im)));
        assert!(!cover.regions()[0].contains(&q(6, im)));
    }
    let matrix = |n, m| DMatrix::from_fn(n, m, |i, j| point(i128::from(i == j)));
    let empty = matrix(0, 0).verified_gershgorin(1)?;
    groups(&empty, &[]);
    let maximum = matrix(32, 32).verified_gershgorin(4096)?;
    groups(&maximum, &[(0..32).collect()]);
    assert_eq!(
        matrix(2, 1).verified_gershgorin(1),
        Err(VerificationError::System(SolveError::NonSquare {
            rows: 2,
            columns: 1
        }))
    );
    assert_eq!(
        matrix(1, 1).verified_gershgorin(0),
        Err(VerificationError::Limit)
    );
    for (n, p) in [(1, 4097), (33, 1)] {
        assert!(matrix(n, n).verified_gershgorin(p).is_ok());
    }
    let mut a = DMatrix::from_element(2, 2, Entry::new(point(0), point(0)));
    let oversized = format!("{}e-512", "1".repeat(1025)).parse::<D>()?;
    for wide in [D::new(1, 1025), D::new(1, -1024), oversized] {
        a[(1, 0)].im = Axis::singleton(wide)?;
        assert!(a.verified_gershgorin(1).is_ok());
    }
    a[(1, 0)].im = Axis::singleton(D::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?)?;
    assert!(matches!(
        a.verified_gershgorin(1),
        Err(VerificationError::Arithmetic(_))
    ));
    a[(1, 0)].im = Axis::singleton(D::new(0, i32::MAX))?;
    assert_eq!(a.verified_gershgorin(1)?.regions()[1].radius(), &Q::ZERO);
    Ok(())
}
