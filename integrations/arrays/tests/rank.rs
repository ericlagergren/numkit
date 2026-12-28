//! Exact rank certificates and deterministic right-nullspace bases.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::Rational as Q;
use numkit_arrays::{ExactRankFactorization, SolveError};
type Test = Result<(), Box<dyn std::error::Error>>;

// C is selected from A, F has pivot columns I, and A = C F.
// The free rows of the nullspace basis are I and A K = 0.
fn verify(m: usize, n: usize, a: &[Q], pivots: &[usize]) -> Result<(), SolveError> {
    macro_rules! check {
        ($matrix:expr) => {{
            let factors = $matrix.exact_rank_factorization()?;
            assert_eq!(factors.pivot_columns(), pivots);
            let r = factors.rank();
            assert_eq!(r, pivots.len());
            let c = factors.columns();
            let f = factors.coordinates();
            assert_eq!((c.nrows(), c.ncols()), (m, r));
            assert_eq!((f.nrows(), f.ncols()), (r, n));
            for (k, &p) in pivots.iter().enumerate() {
                for i in 0..m {
                    assert_eq!(c[(i, k)], a[i * n + p]);
                }
                for i in 0..r {
                    assert_eq!(f[(i, p)], if i == k { Q::ONE } else { Q::ZERO });
                }
                for j in 0..p {
                    assert_eq!(f[(k, j)], Q::ZERO);
                }
            }
            for i in 0..m {
                for j in 0..n {
                    let sum: Q = (0..r).map(|k| &c[(i, k)] * &f[(k, j)]).sum();
                    assert_eq!(sum, a[i * n + j]);
                }
            }
            let basis = factors.right_nullspace()?;
            assert_eq!((basis.nrows(), basis.ncols()), (n, n - r));
            for (k, free) in (0..n).filter(|j| !pivots.contains(j)).enumerate() {
                for j in 0..n - r {
                    assert_eq!(basis[(free, j)], if j == k { Q::ONE } else { Q::ZERO });
                }
                for i in 0..m {
                    let sum: Q = (0..n).map(|j| &a[i * n + j] * &basis[(j, k)]).sum();
                    assert_eq!(sum, Q::ZERO);
                }
            }
        }};
    }
    #[cfg(feature = "ndarray")]
    check!(ndarray::ArrayView2::from_shape((m, n), a).unwrap());
    #[cfg(feature = "nalgebra")]
    check!(nalgebra::DMatrix::from_row_slice(m, n, a));
    Ok(())
}

// On a matrix with at most two rows or columns the first nonzero
// column and the first nonvanishing 2×2 minor determine every pivot.
fn minor_pivots(m: usize, n: usize, a: &[i128]) -> Vec<usize> {
    let Some(first) = (0..n).find(|&j| (0..m).any(|i| a[i * n + j] != 0)) else {
        return Vec::new();
    };
    let mut pivots = vec![first];
    for j in first + 1..n {
        if (0..m).any(|i| {
            (0..i).any(|k| a[i * n + first] * a[k * n + j] != a[k * n + first] * a[i * n + j])
        }) {
            pivots.push(j);
            break;
        }
    }
    pivots
}

#[test]
fn ternary_rectangles_and_transposes() -> Test {
    for mut seed in 0..729 {
        let a: [i128; 6] = core::array::from_fn(|_| {
            let v = seed % 3 - 1;
            seed /= 3;
            v
        });
        let t = [0, 3, 1, 4, 2, 5].map(|i| a[i]);
        verify(2, 3, &a.map(Q::from_integer), &minor_pivots(2, 3, &a))?;
        verify(3, 2, &t.map(Q::from_integer), &minor_pivots(3, 2, &t))?;
    }
    Ok(())
}

#[test]
fn nonadjacent_pivots_and_multiple_row_swaps() -> Test {
    // Original columns 1, 3 and 5 restrict to a permutation on the
    // first three rows. All other columns are exact combinations.
    let c = [[0, 0, 1], [1, 0, 0], [0, 1, 1], [2, -1, 0]];
    let mut a = Vec::new();
    for [x, y, z] in c {
        let [x, y, z] = [x, y, z].map(Q::from_integer);
        let w = &x * Q::new(1, 3)? - &y * Q::from_integer(7) + &z * Q::new(4, 5)?;
        a.extend([
            Q::ZERO,
            x.clone(),
            &x * Q::from_integer(3),
            y.clone(),
            &y * Q::new(1, 2)? - &x * Q::from_integer(2),
            z,
            w,
        ]);
    }
    verify(4, 7, &a, &[1, 3, 5])?;
    let epsilon = Q::new(1, 10_u128.pow(36))?;
    verify(2, 2, &[Q::ONE, Q::ONE, Q::ONE, Q::ONE + epsilon], &[0, 1])?;
    Ok(())
}

#[test]
fn zero_matrices_and_empty_axes() -> Test {
    for (m, n) in [(0, 0), (0, 4), (4, 0), (2, 5), (5, 2)] {
        verify(m, n, &vec![Q::ZERO; m * n], &[])?;
    }
    Ok(())
}

#[test]
fn very_wide_empty_inputs_delay_the_basis_allocation() -> Test {
    // First n² overflows usize, then n² fits but the bytes cannot fit.
    for n in [
        1usize << (usize::BITS / 2 + 1),
        1usize << (usize::BITS / 2 - 1),
    ] {
        macro_rules! check {
            ($matrix:expr) => {{
                let f = $matrix.exact_rank_factorization()?;
                assert_eq!(f.rank(), 0);
                assert_eq!((f.coordinates().nrows(), f.coordinates().ncols()), (0, n));
                assert_eq!(f.right_nullspace(), Err(SolveError::Capacity));
                assert!(f.pivot_columns().is_empty());
            }};
        }
        #[cfg(feature = "ndarray")]
        check!(ndarray::Array2::<Q>::from_shape_vec((0, n), Vec::new())?);
        #[cfg(feature = "nalgebra")]
        check!(nalgebra::DMatrix::<Q>::from_vec(0, n, Vec::new()));
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn reversed_strided_view() -> Test {
    use ndarray::{arr2, s};
    let data =
        arr2(&[[9, 2, 9, 1, 9, 0], [9, 0, 9, 2, 9, 1], [9, 2, 9, 3, 9, 1]]).mapv(Q::from_integer);
    let view = data.slice(s![..;-1,1..;2]);
    let f = view.exact_rank_factorization()?;
    assert_eq!(f.pivot_columns(), [0, 1]);
    assert_eq!(f.columns(), view.slice(s![.., ..2]));
    assert_eq!(
        f.right_nullspace()?,
        arr2(&[[Q::new(1, 4)?], [Q::new(-1, 2)?], [Q::ONE]])
    );
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn static_input_with_a_leading_zero_column() -> Test {
    use nalgebra::SMatrix;
    let a = SMatrix::<Q, 2, 4>::from_row_slice(&[0, 1, 3, 0, 0, 2, 6, 1].map(Q::from_integer));
    let f = a.exact_rank_factorization()?;
    assert_eq!(f.pivot_columns(), [1, 3]);
    assert_eq!(
        f.right_nullspace()?.as_slice(),
        [1, 0, 0, 0, 0, -3, 1, 0].map(Q::from_integer)
    );
    Ok(())
}
