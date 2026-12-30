//! Singular count checks against exact low-order Gram spectra.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{Decimal as D, Interval, MAX_EXPONENT};
use numkit_arrays::{
    InertiaError, SingularCountBounds as Counts, SingularCountError as Error, VerificationError,
    VerifiedSingularCounts,
};

type Entry = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;
type Outcome = Result<Counts, Error>;

fn run(rows: usize, columns: usize, data: &[Entry], threshold: &D) -> Outcome {
    #[cfg(feature = "ndarray")]
    let nd = ndarray::ArrayView2::from_shape((rows, columns), data)
        .unwrap()
        .verified_singular_counts(threshold);
    #[cfg(feature = "nalgebra")]
    let na =
        nalgebra::DMatrix::from_row_slice(rows, columns, data).verified_singular_counts(threshold);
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

fn point(x: i128) -> Entry {
    Entry::singleton(x.into()).unwrap()
}

fn exact(below: usize, equal: usize, above: usize) -> Counts {
    Counts {
        below: below..=below,
        equal: equal..=equal,
        above: above..=above,
    }
}

// Inertia of A Aᵀ − t² I from the trace and determinant for A of size
// 2×3. No eigenvalue approximation or symmetric dilation is used.
fn reference([a, b, c, d, e, f]: [i128; 6], t: i128) -> (usize, usize, usize) {
    let x = a * a + b * b + c * c - t * t;
    let y = d * d + e * e + f * f - t * t;
    let z = a * d + b * e + c * f;
    let det = x * y - z * z;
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

fn both(data: &[Entry; 6], threshold: &D) -> Outcome {
    let transpose = [0, 3, 1, 4, 2, 5].map(|i| data[i].clone());
    let wide = run(2, 3, data, threshold)?;
    assert_eq!(run(3, 2, &transpose, threshold)?, wide);
    Ok(wide)
}

#[test]
fn exact_rank_and_repeated_nonzero_thresholds() -> Test {
    for sign in [-1, 1] {
        assert_eq!(run(1, 1, &[point(sign)], &D::ZERO)?, exact(0, 0, 1));
        assert_eq!(run(1, 1, &[point(sign)], &-D::ZERO)?, exact(0, 0, 1));
        assert_eq!(run(1, 1, &[point(sign)], &D::ONE)?, exact(0, 1, 0));
    }
    assert_eq!(run(1, 1, &[point(0)], &D::ZERO)?, exact(0, 1, 0));
    let tie = [3, 4, 0, -4, 3, 0].map(point);
    assert_eq!(both(&tie, &D::new(499, 2))?, exact(0, 0, 2));
    assert_eq!(both(&tie, &D::from(5))?, exact(0, 2, 0));
    assert_eq!(both(&tie, &D::new(501, 2))?, exact(2, 0, 0));

    // One singular value 0 and one sqrt(45). The extra zero in the
    // dilation and the zero partner must not appear in these counts.
    let deficient = [1, 2, 2, 2, 4, 4].map(point);
    assert_eq!(both(&deficient, &D::ZERO)?, exact(0, 1, 1));
    assert_eq!(both(&deficient, &D::from(6))?, exact(1, 0, 1));
    assert_eq!(both(&deficient, &D::from(7))?, exact(2, 0, 0));
    Ok(())
}

#[test]
fn exact_gram_decisions() -> Test {
    for mut code in 0..729 {
        let x = core::array::from_fn(|_| {
            let v = code % 3 - 1;
            code /= 3;
            v
        });
        let data = x.map(point);
        for threshold in [0, 1, 2, 3] {
            let (lo, ties, hi) = reference(x, threshold);
            assert_eq!(run(2, 3, &data, &D::from(threshold))?, exact(lo, ties, hi));
        }
    }
    Ok(())
}

#[test]
fn mirrored_corners_and_clipped_counts() -> Test {
    for mid in [
        [0; 6],
        [9, -1, 0, 1, 9, 0],
        [2, 4, 6, 1, 2, 3],
        [1, -5, 3, 0, 0, 0],
    ] {
        let data = mid.map(|m: i128| Entry::new(D::from(m - 1), D::from(m + 1)).unwrap());
        for threshold in [0, 1, 3, 7, 10] {
            let report = both(&data, &D::from(threshold))?;
            for count in [&report.below, &report.equal, &report.above] {
                assert!(!count.is_empty() && *count.end() <= 2);
            }
            for bits in 0..=64 {
                // Choose each entry once. Its transposed copy in the
                // dilation represents the same real number.
                let corner = core::array::from_fn(|i| {
                    let delta = if bits == 64 {
                        0
                    } else if bits & (1 << i) == 0 {
                        -1
                    } else {
                        1
                    };
                    mid[i] + delta
                });
                let (x, y, z) = reference(corner, threshold);
                assert!(report.below.contains(&x));
                assert!(report.equal.contains(&y));
                assert!(report.above.contains(&z));
            }
        }
    }

    let unit = Entry::new(-D::ONE, D::ONE)?;
    let row = [unit.clone(), unit.clone(), unit];
    let rank = run(1, 3, &row, &D::ZERO)?;
    assert_eq!(rank.below, 0..=0);
    assert_eq!(rank.above, 0..=1);
    assert_eq!(rank.equal, 0..=1);
    // Both raw extremal inertia counts can exceed the one-entry list.
    let near = run(1, 3, &row, &D::new(1, 2))?;
    assert_eq!(
        near,
        Counts {
            below: 0..=1,
            equal: 0..=1,
            above: 0..=1
        }
    );
    assert_eq!(run(1, 3, &row, &D::from(4))?, exact(1, 0, 0));
    let stable = [Entry::new(D::from(2), D::from(4))?];
    assert_eq!(run(1, 1, &stable, &D::ZERO)?, exact(0, 0, 1));
    Ok(())
}

#[test]
fn shape_scale_and_threshold_limits() -> Test {
    for (m, n) in [(0, 0), (0, 32), (32, 0)] {
        for t in [D::ZERO, D::ONE] {
            assert_eq!(run(m, n, &[], &t)?, exact(0, 0, 0));
        }
    }
    assert_eq!(run(0, 33, &[], &D::ZERO)?, exact(0, 0, 0));
    assert!(run(2, 31, &vec![point(1); 62], &D::ONE).is_ok());
    for x in [D::INFINITY, -D::INFINITY, D::NAN, -D::ONE] {
        assert_eq!(run(1, 1, &[point(0)], &x), Err(Error::InvalidThreshold));
    }
    for e in [1024, -1025] {
        let v = D::from_parts(false, 1u8.into(), e)?;
        assert_eq!(run(1, 1, &[point(0)], &v)?, exact(1, 0, 0));
        assert_eq!(
            run(1, 1, &[Entry::singleton(v)?], &D::ZERO)?,
            exact(0, 0, 1)
        );
    }
    let max_v = D::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    assert!(matches!(
        run(1, 1, &[point(0)], &max_v),
        Err(Error::Inertia(InertiaError::Verification(
            VerificationError::Arithmetic(_)
        )))
    ));
    assert!(matches!(
        run(1, 1, &[Entry::singleton(max_v)?], &D::ZERO),
        Err(Error::Inertia(InertiaError::Verification(
            VerificationError::Arithmetic(_)
        )))
    ));
    let tiny = D::from_parts(false, 1u8.into(), -1024)?;
    let huge = D::from_parts(false, 1u8.into(), 1023)?;
    let zero = D::from_parts(false, 0u8.into(), MAX_EXPONENT)?;
    let mut data = vec![Entry::singleton(zero.clone())?; 16 * 16];
    for i in 0..16 {
        data[17 * i] = Entry::singleton(if i < 9 { tiny.clone() } else { -&huge })?;
    }
    assert_eq!(run(16, 16, &data, &zero)?, exact(0, 0, 16));
    assert_eq!(run(16, 16, &data, &tiny)?, exact(0, 9, 7));
    assert_eq!(run(16, 16, &data, &huge)?, exact(9, 7, 0));
    Ok(())
}
