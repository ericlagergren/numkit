//! Independent Hermitian inertia tests on point and uncertain boxes.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{Complex, Decimal as D, Interval, MAX_EXPONENT};
use numkit_arrays::{
    InertiaBounds, InertiaError, SolveError, VerificationError, VerifiedHermitianInertia,
};

type Axis = Interval<D>;
type Entry = Complex<Axis>;
type Test = Result<(), Box<dyn std::error::Error>>;
type Outcome = Result<InertiaBounds, InertiaError>;

fn run(rows: usize, columns: usize, data: &[Entry], shift: &D) -> Outcome {
    #[cfg(feature = "ndarray")]
    let nd = ndarray::ArrayView2::from_shape((columns, rows), data)
        .unwrap()
        .t()
        .verified_hermitian_inertia(shift);
    #[cfg(feature = "nalgebra")]
    let na =
        nalgebra::DMatrix::from_column_slice(rows, columns, data).verified_hermitian_inertia(shift);
    #[cfg(all(feature = "ndarray", feature = "nalgebra"))]
    assert_eq!(nd, na);
    #[cfg(feature = "ndarray")]
    {
        nd
    }
    #[cfg(not(feature = "ndarray"))]
    {
        na
    }
}

fn point(x: i128) -> Axis {
    Axis::singleton(x.into()).unwrap()
}
fn z(a: i128, b: i128) -> Entry {
    Entry::new(point(a), point(b))
}
fn exact(m: usize, ties: usize, p: usize) -> InertiaBounds {
    InertiaBounds {
        negative: m..=m,
        zero: ties..=ties,
        positive: p..=p,
    }
}

// Trace and determinant of the shifted two-row matrix. The off-diagonal
// product is a squared modulus, including the imaginary component.
fn signs([a, b, c, d]: [i128; 4], shift: i128) -> (usize, usize, usize) {
    let x = a - shift;
    let y = d - shift;
    let det = x * y - b * b - c * c;
    if det < 0 {
        return (1, 0, 1);
    }
    let rank = if det > 0 { 2 } else { 1 };
    match (x + y).cmp(&0) {
        core::cmp::Ordering::Greater => (0, 2 - rank, rank),
        core::cmp::Ordering::Less => (rank, 2 - rank, 0),
        core::cmp::Ordering::Equal => (0, 2, 0),
    }
}

#[test]
fn exact_two_by_two_and_repeated_ties() -> Test {
    for mut code in 0..625 {
        let x = core::array::from_fn(|_| {
            let v = code % 5 - 2;
            code /= 5;
            v
        });
        let [a, b, c, d] = x;
        let data = [z(a, 0), z(b, c), z(b, -c), z(d, 0)];
        for shift in [-1, 0, 1] {
            let (m, t, p) = signs(x, shift);
            assert_eq!(run(2, 2, &data, &D::from(shift))?, exact(m, t, p));
        }
    }
    // Two copies of a zero-diagonal block with eigenvalues ±5.
    let mut data = vec![z(0, 0); 16];
    for i in [0, 10] {
        data[i + 1] = z(3, 4);
        data[i + 4] = z(3, -4);
    }
    assert_eq!(run(4, 4, &data, &D::from(5))?, exact(2, 2, 0));
    assert_eq!(run(4, 4, &data, &D::from(-5))?, exact(0, 2, 2));
    assert_eq!(run(4, 4, &data, &D::ZERO)?, exact(2, 0, 2));
    Ok(())
}

#[test]
fn shifted_complex_congruence() -> Test {
    // L diag(d) L* with unit lower triangular Gaussian-integer L,
    // shifted by 3/4 on each diagonal.
    let d = [3, -2, 0, 4, 0, -1, 7];
    let l = |i: usize, j: usize| match i.cmp(&j) {
        core::cmp::Ordering::Less => (0i128, 0i128),
        core::cmp::Ordering::Equal => (1, 0),
        core::cmp::Ordering::Greater => {
            (((7 * i + j) % 5) as i128 - 2, ((i + 3 * j) % 7) as i128 - 3)
        }
    };
    let mut data = Vec::new();
    for j in 0..d.len() {
        for i in 0..d.len() {
            let mut re = 0;
            let mut im = 0;
            for (k, t) in d.iter().enumerate() {
                let (a, b) = l(i, k);
                let (u, v) = l(j, k);
                re += (a * u + b * v) * t;
                im += (b * u - a * v) * t;
            }
            let real = if i == j {
                Axis::singleton(D::new(100 * re + 75, 2))?
            } else {
                point(re)
            };
            data.push(Entry::new(real, point(im)));
        }
    }
    assert_eq!(run(7, 7, &data, &D::new(75, 2))?, exact(2, 2, 3));
    Ok(())
}

#[test]
fn conjugate_boxes_preserve_all_corner_counts() -> Test {
    for (center, radius) in [
        ([0, 0, 0, 0], [1, 2, 1, 1]),
        ([8, 1, 3, 10], [1, 1, 2, 2]),
        ([-7, 2, -3, 6], [0, 2, 1, 0]),
        ([1, 0, 2, 1], [1, 1, 2, 0]),
        ([2, 0, 0, 2], [1, 0, 0, 1]),
    ] {
        let axis = |i: usize| {
            Axis::new(
                D::from(center[i] - radius[i]),
                D::from(center[i] + radius[i]),
            )
        };
        let neg = Axis::new(
            D::from(-center[2] - radius[2]),
            D::from(-center[2] + radius[2]),
        )?;
        let data = [
            Entry::new(axis(0)?, point(0)),
            Entry::new(axis(1)?, axis(2)?),
            Entry::new(axis(1)?, neg),
            Entry::new(axis(3)?, point(0)),
        ];
        let [a, b, c, d] = center;
        let [r, s, t, u] = radius;
        for shift in -9..=12 {
            let result = run(2, 2, &data, &D::from(shift))?;
            let (m_hi, _, p_lo) = signs([a - r - s - t, b, c, d - u - s - t], shift);
            let (m_lo, _, p_hi) = signs([a + r + s + t, b, c, d + u + s + t], shift);
            assert_eq!(result.negative, m_lo..=m_hi);
            assert_eq!(result.positive, p_lo..=p_hi);
            for bits in 0..=16 {
                let one = core::array::from_fn(|i| {
                    if bits == 16 {
                        center[i]
                    } else if bits & (1 << i) == 0 {
                        center[i] - radius[i]
                    } else {
                        center[i] + radius[i]
                    }
                });
                let (m, z, p) = signs(one, shift);
                assert!(result.negative.contains(&m));
                assert!(result.zero.contains(&z));
                assert!(result.positive.contains(&p));
            }
        }
    }
    Ok(())
}

#[test]
fn strict_conjugacy_and_real_diagonal() -> Test {
    let symmetric = Axis::new(-D::ONE, D::ONE)?;
    let invalid = Err(InertiaError::NotSymmetric { row: 0, column: 0 });
    for im in [point(1), symmetric, Axis::new(D::ZERO, D::ONE)?] {
        assert_eq!(run(1, 1, &[Entry::new(point(2), im)], &D::ZERO), invalid);
    }
    let mut data = [z(4, 0), z(2, 3), z(2, -3), z(4, 0)];
    data[1].im = Axis::new(D::ONE, D::from(5))?;
    let off_diagonal = Err(InertiaError::NotSymmetric { row: 1, column: 0 });
    assert_eq!(run(2, 2, &data, &D::ZERO), off_diagonal);
    data[2].im = Axis::new(D::from(-5), -D::ONE)?;
    assert!(run(2, 2, &data, &D::ZERO).is_ok());
    data[2].re = Axis::new(D::ONE, D::from(3))?;
    assert_eq!(run(2, 2, &data, &D::ZERO), off_diagonal);
    Ok(())
}

#[test]
fn empty_shape_and_endpoint_limits() -> Test {
    assert_eq!(run(0, 0, &[], &D::ZERO)?, exact(0, 0, 0));
    assert_eq!(
        run(1, 2, &[z(0, 0), z(0, 0)], &D::ZERO),
        Err(InertiaError::Verification(VerificationError::System(
            SolveError::NonSquare {
                rows: 1,
                columns: 2
            }
        )))
    );
    for shift in [D::NAN, D::INFINITY, -D::INFINITY] {
        assert_eq!(
            run(1, 1, &[z(0, 0)], &shift),
            Err(InertiaError::NonFiniteShift)
        );
    }
    assert_eq!(run(17, 17, &vec![z(0, 0); 289], &D::ONE)?, exact(17, 0, 0));
    for e in [1024, -1025] {
        let x = D::from_parts(false, 1u8.into(), e)?;
        assert!(run(1, 1, &[z(1, 0)], &x).is_ok());
        let ok = Axis::singleton(x)?;
        assert_eq!(
            run(1, 1, &[Entry::new(ok.clone(), point(0))], &D::ZERO)?,
            exact(0, 0, 1)
        );
        assert_eq!(
            run(1, 1, &[Entry::new(point(0), ok)], &D::ZERO),
            Err(InertiaError::NotSymmetric { row: 0, column: 0 })
        );
    }
    let max_x = D::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    assert!(matches!(
        run(1, 1, &[z(1, 0)], &max_x),
        Err(InertiaError::Verification(VerificationError::Arithmetic(_)))
    ));
    let bad = Axis::singleton(max_x)?;
    assert!(matches!(
        run(1, 1, &[Entry::new(bad.clone(), point(0))], &D::ZERO),
        Err(InertiaError::Verification(VerificationError::Arithmetic(_)))
    ));
    assert!(matches!(
        run(1, 1, &[Entry::new(point(0), bad)], &D::ZERO),
        Err(InertiaError::Verification(VerificationError::Arithmetic(_)))
    ));
    let zero = Axis::singleton(D::from_parts(true, 0u8.into(), MAX_EXPONENT)?)?;
    let tiny = D::from_parts(false, 1u8.into(), -1024)?;
    let mut data = vec![Entry::new(zero.clone(), zero.clone()); 256];
    for i in 0..16 {
        data[i * 17] = Entry::new(Axis::singleton(tiny.clone())?, zero.clone());
    }
    assert_eq!(run(16, 16, &data, &tiny)?, exact(0, 16, 0));
    assert_eq!(run(16, 16, &data, &D::ZERO)?, exact(0, 0, 16));
    Ok(())
}
