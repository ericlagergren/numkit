//! Shifted inertia from independent determinant tests and known congruences.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]

use numkit::{Decimal as D, Interval, MAX_EXPONENT};
use numkit_arrays::{InertiaBounds, InertiaError, SolveError, VerificationError, VerifiedInertia};

type Entry = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;
type Outcome = Result<InertiaBounds, InertiaError>;

fn run(rows: usize, columns: usize, data: &[Entry], shift: &D) -> Outcome {
    #[cfg(feature = "ndarray")]
    let nd = ndarray::ArrayView2::from_shape((columns, rows), data)
        .unwrap()
        .t()
        .verified_inertia(shift);
    #[cfg(feature = "nalgebra")]
    let na = nalgebra::DMatrix::from_column_slice(rows, columns, data).verified_inertia(shift);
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

fn counts(negative: usize, zero: usize, positive: usize) -> InertiaBounds {
    InertiaBounds {
        negative: negative..=negative,
        zero: zero..=zero,
        positive: positive..=positive,
    }
}

// Exact spectrum signs for [[a,b],[b,d]], without dividing or taking roots.
fn signs(a: i128, b: i128, d: i128) -> (usize, usize, usize) {
    let det = a * d - b * b;
    if det < 0 {
        return (1, 0, 1);
    }
    let rank = if det > 0 { 2 } else { 1 };
    match (a + d).cmp(&0) {
        core::cmp::Ordering::Greater => (0, 2 - rank, rank),
        core::cmp::Ordering::Less => (rank, 2 - rank, 0),
        core::cmp::Ordering::Equal => (0, 2, 0),
    }
}

#[test]
fn all_small_two_by_two_point_matrices() -> Test {
    for a in -3..=3 {
        for b in -3..=3 {
            for d in -3..=3 {
                let data = [a, b, b, d].map(point);
                for s in [-1, 0, 1] {
                    let (m, z, p) = signs(a - s, b, d - s);
                    assert_eq!(run(2, 2, &data, &D::from(s))?, counts(m, z, p));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn block_pivots_at_start_and_after_congruence() -> Test {
    // First row zero. After the permutation and two-row pivot at b=1,
    // the remaining nonzero diagonal is −2·2·1/1 = −4.
    let a = [[0, 0, 0, 0], [0, 0, 1, 2], [0, 1, 0, 1], [0, 2, 1, 0]];
    for sign in [-1, 1] {
        let data = a
            .into_iter()
            .flatten()
            .map(|v| point(sign * v))
            .collect::<Vec<_>>();
        let expected = if sign > 0 {
            counts(2, 1, 1)
        } else {
            counts(1, 1, 2)
        };
        assert_eq!(run(4, 4, &data, &D::ZERO)?, expected);
    }
    // First pivot 2. The Schur complement is the preceding 3×3
    // nonzero block, requiring a two-row pivot at the second step.
    let b = [[2, 2, -4, 2], [2, 2, -3, 4], [-4, -3, 8, -3], [2, 4, -3, 2]];
    let mut data = Vec::new();
    for (i, row) in b.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            data.push(Entry::singleton(D::new(if i == j { v + 7 } else { v }, 4))?);
        }
    }
    assert_eq!(run(4, 4, &data, &D::new(7, 4))?, counts(2, 0, 2));
    Ok(())
}

#[test]
fn dense_congruence_at_extreme_scales() -> Test {
    // Reverse the coordinates of L diag(d) Lᵀ. Unit triangular L is
    // invertible, so the inertia is that of d at every positive scale.
    let d = [4, -3, 0, 2, 0, -5, 1, -7];
    let l = |i: usize, j: usize| match i.cmp(&j) {
        core::cmp::Ordering::Less => 0i128,
        core::cmp::Ordering::Equal => 1,
        core::cmp::Ordering::Greater => ((i * 17 + j * 7) % 9) as i128 - 4,
    };
    for scale in [-1000, 0, 1024] {
        let mut data = Vec::new();
        for i in (0..d.len()).rev() {
            for j in (0..d.len()).rev() {
                let v = d
                    .iter()
                    .enumerate()
                    .map(|(k, x)| l(i, k) * x * l(j, k))
                    .sum();
                data.push(Entry::singleton(D::new(v, scale))?);
            }
        }
        assert_eq!(run(8, 8, &data, &D::ZERO)?, counts(3, 2, 3));
    }
    Ok(())
}

#[test]
fn mirrored_members_and_shifted_brackets() -> Test {
    for (a, b, d, r, s, t) in [
        (3, 0, 3, 1, 1, 1),
        (-4, 1, 4, 0, 2, 1),
        (1, 0, 1, 0, 1, 0),
        (0, 1, 0, 2, 1, 3),
        (-2, -2, -2, 0, 0, 1),
    ] {
        let entry = |x: i128, r: i128| Entry::new(D::from(x - r), D::from(x + r));
        let data = [entry(a, r)?, entry(b, s)?, entry(b, s)?, entry(d, t)?];
        for shift in -5..=5 {
            let report = run(2, 2, &data, &D::from(shift))?;
            let (m_hi, _, p_lo) = signs(a - shift - r - s, b, d - shift - t - s);
            let (m_lo, _, p_hi) = signs(a - shift + r + s, b, d - shift + t + s);
            assert_eq!(report.negative, m_lo..=m_hi);
            assert_eq!(report.positive, p_lo..=p_hi);
            for x in [a - r, a, a + r] {
                for y in [b - s, b, b + s] {
                    for z in [d - t, d, d + t] {
                        let (m, k, p) = signs(x - shift, y, z - shift);
                        assert!(report.negative.contains(&m));
                        assert!(report.zero.contains(&k));
                        assert!(report.positive.contains(&p));
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn repeated_eigenvalues_and_saturation() -> Test {
    let mut data = vec![point(0); 16];
    data[0] = point(1);
    data[5] = point(1);
    data[10] = Entry::new(D::new(0, 1), D::new(5, 1))?;
    data[15] = Entry::new(D::new(15, 1), D::new(20, 1))?;
    assert_eq!(run(4, 4, &data, &D::ONE)?, counts(1, 2, 1));

    // At shift one, either sign may occur four times. The lower bound
    // on zero eigenvalues must saturate even when the maxima sum to eight.
    for i in 0..4 {
        data[5 * i] = Entry::new(D::ZERO, D::from(2))?;
    }
    let family = run(4, 4, &data, &D::ONE)?;
    assert_eq!(
        family,
        InertiaBounds {
            negative: 0..=4,
            zero: 0..=4,
            positive: 0..=4
        }
    );
    assert_eq!(run(4, 4, &data, &D::ZERO)?.negative, 0..=0);
    assert_eq!(run(4, 4, &data, &D::from(2))?.positive, 0..=0);
    assert_eq!(run(4, 4, &data, &-D::ONE)?, counts(0, 0, 4));
    Ok(())
}

#[test]
fn symmetry_and_limits() -> Test {
    assert_eq!(run(0, 0, &[], &D::ZERO)?, counts(0, 0, 0));
    let same = [
        point(1),
        Entry::singleton(D::new(10, 1))?,
        point(1),
        point(1),
    ];
    assert_eq!(run(2, 2, &same, &D::ZERO)?, counts(0, 1, 1));
    let asym = [point(0), Entry::new(-D::ONE, D::ONE)?, point(0), point(0)];
    assert_eq!(
        run(2, 2, &asym, &D::ZERO),
        Err(InertiaError::NotSymmetric { row: 1, column: 0 })
    );
    assert_eq!(
        run(1, 2, &[point(0), point(0)], &D::ZERO),
        Err(InertiaError::Verification(VerificationError::System(
            SolveError::NonSquare {
                rows: 1,
                columns: 2
            }
        )))
    );
    for x in [D::NAN, D::INFINITY, -D::INFINITY] {
        assert_eq!(
            run(1, 1, &[point(0)], &x),
            Err(InertiaError::NonFiniteShift)
        );
    }
    assert_eq!(
        run(33, 33, &vec![point(0); 33 * 33], &D::ZERO)?,
        counts(0, 33, 0)
    );
    for exp in [1024, -1025] {
        let x = D::from_parts(false, 1u8.into(), exp)?;
        assert_eq!(run(1, 1, &[point(0)], &x)?, counts(1, 0, 0));
        assert_eq!(
            run(1, 1, &[Entry::singleton(x)?], &D::ZERO)?,
            counts(0, 0, 1)
        );
    }
    let max_exp = D::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    assert!(matches!(
        run(1, 1, &[point(0)], &max_exp),
        Err(InertiaError::Verification(VerificationError::Arithmetic(_)))
    ));
    assert!(matches!(
        run(1, 1, &[Entry::singleton(max_exp)?], &D::ZERO),
        Err(InertiaError::Verification(VerificationError::Arithmetic(_)))
    ));
    let tiny = Entry::singleton(D::from_parts(false, 1u8.into(), -1024)?)?;
    let extra = Entry::singleton(D::from_parts(false, 10u8.into(), -1025)?)?;
    assert_eq!(
        run(2, 2, &[point(0), extra, tiny, point(0)], &D::ZERO)?,
        counts(1, 0, 1)
    );
    let zero = D::from_parts(false, 0u8.into(), MAX_EXPONENT)?;
    let mut matrix = vec![Entry::singleton(zero.clone())?; 32 * 32];
    let shift = D::from_parts(false, 1u8.into(), 1023)?;
    for i in 0..32 {
        matrix[i * 33] = Entry::singleton(shift.clone())?;
    }
    assert_eq!(run(32, 32, &matrix, &zero)?, counts(0, 0, 32));
    assert_eq!(run(32, 32, &matrix, &shift)?, counts(0, 32, 0));
    Ok(())
}
