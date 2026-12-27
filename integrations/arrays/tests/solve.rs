//! Exact square systems, pivoting and shape checks on both array adapters.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::Rational as Q;
use numkit_arrays::{ExactDeterminant, ExactSolve, SolveError};

fn check_solution(
    matrix: &impl Index<(usize, usize), Output = Q>,
    x: &impl Index<usize, Output = Q>,
    rhs: &impl Index<usize, Output = Q>,
    n: usize,
) {
    for i in 0..n {
        let mut sum = Q::ZERO;
        for j in 0..n {
            sum += &matrix[(i, j)] * &x[j];
        }
        assert_eq!(sum, rhs[i]);
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};

    use super::{ExactDeterminant, ExactSolve, Q, SolveError, check_solution};

    #[test]
    fn two_swaps_with_transpose_and_reversed_rhs() -> Result<(), Box<dyn std::error::Error>> {
        let data = arr2(&[[0, 0, 2], [3, 0, 1], [0, 4, 1]]).mapv(Q::from_integer);
        let a = data.t();
        let values = arr1(&[1, 2, 3]).mapv(Q::from_integer);
        let b = values.slice(s![..;-1]);
        assert_eq!(a.exact_determinant()?, Q::from_integer(24));
        let x = a.exact_solve(&b)?;
        assert_eq!(x, arr1(&[Q::new(-1, 4)?, Q::ONE, Q::new(1, 2)?]));
        check_solution(&a, &x, &b, 3);
        Ok(())
    }

    #[test]
    fn hilbert_matrix() -> Result<(), Box<dyn std::error::Error>> {
        let a = Array2::from_shape_fn((6, 6), |(i, j)| Q::new(1, (i + j + 1) as u128).unwrap());
        // Cauchy's determinant formula gives (0! ... 5!)^4 / (0! ... 11!).
        assert_eq!(a.exact_determinant()?, Q::new(1, 186_313_420_339_200_000)?);
        let b = Array1::from_elem(6, Q::ONE);
        let x = a.exact_solve(&b)?;
        check_solution(&a, &x, &b, 6);
        Ok(())
    }

    #[test]
    fn all_three_by_three_binary_matrices() -> Result<(), SolveError> {
        let rhs = arr1(&[1, -2, 3]).mapv(Q::from_integer);
        for bits in 0i128..512 {
            let [a, b, c, d, e, f, g, h, i] = core::array::from_fn(|k| (bits >> k) & 1);
            let det = a * (e * i - h * f) - b * (d * i - g * f) + c * (d * h - g * e);
            let matrix = arr2(&[[a, b, c], [d, e, f], [g, h, i]]).mapv(Q::from_integer);
            assert_eq!(matrix.exact_determinant()?, Q::from_integer(det));
            if det == 0 {
                assert!(matches!(
                    matrix.exact_solve(&rhs),
                    Err(SolveError::Singular { .. })
                ));
            } else {
                let x = matrix.exact_solve(&rhs)?;
                check_solution(&matrix, &x, &rhs, 3);
            }
        }
        Ok(())
    }

    #[test]
    fn length_before_singularity_and_no_unique_solution() -> Result<(), SolveError> {
        let a = arr2(&[[1, 2], [2, 4]]).mapv(Q::from_integer);
        assert_eq!(a.exact_determinant()?, Q::ZERO);
        assert_eq!(
            a.exact_solve(&arr1(&[Q::ZERO])),
            Err(SolveError::Length {
                expected: 2,
                actual: 1
            })
        );
        for b in [arr1(&[Q::ZERO, Q::ZERO]), arr1(&[Q::ZERO, Q::ONE])] {
            assert_eq!(a.exact_solve(&b), Err(SolveError::Singular { column: 1 }));
        }
        Ok(())
    }

    #[test]
    fn empty_and_rectangular() -> Result<(), SolveError> {
        let a = Array2::from_elem((0, 0), Q::ZERO);
        let b = Array1::from_elem(0, Q::ZERO);
        assert_eq!(a.exact_determinant()?, Q::ONE);
        assert_eq!(a.exact_solve(&b)?, b);
        let rect = Array2::from_elem((0, 2), Q::ZERO);
        let error = SolveError::NonSquare {
            rows: 0,
            columns: 2,
        };
        assert_eq!(rect.exact_determinant(), Err(error.clone()));
        assert_eq!(rect.exact_solve(&b), Err(error));
        Ok(())
    }

    #[test]
    fn broadcast_exceeds_dense_working_capacity() {
        // n² elements fit the logical shape, but n² rationals exceed isize::MAX bytes.
        let n = 1usize << (usize::BITS / 2 - 1);
        let data = arr2(&[[Q::ONE]]);
        let a = data.broadcast((n, n)).unwrap();
        assert_eq!(a.exact_determinant(), Err(SolveError::Capacity));
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix2, Vector2};

    use super::{ExactDeterminant, ExactSolve, Q, SolveError, check_solution};

    #[test]
    fn stepped_views_and_one_swap() -> Result<(), Box<dyn std::error::Error>> {
        let data = DMatrix::from_row_slice(3, 3, &[0, 9, 2, 9, 9, 9, 3, 9, 4]).map(Q::from_integer);
        let a = data.view_with_steps((0, 0), (2, 2), (1, 1));
        let values = DVector::from_vec(vec![Q::ONE, Q::ZERO, Q::ONE]);
        let b = values.rows_with_step(0, 2, 1);
        assert_eq!(a.exact_determinant()?, Q::from_integer(-6));
        let x = a.exact_solve(&b)?;
        assert_eq!(x, Vector2::new(Q::new(-1, 3)?, Q::new(1, 2)?));
        check_solution(&a, &x, &b, 2);
        Ok(())
    }

    #[test]
    fn tiny_pivot_is_nonzero() -> Result<(), Box<dyn std::error::Error>> {
        let eps = Q::from_integer(2).checked_powi(-400)?;
        let a = Matrix2::new(Q::ONE, Q::ONE, Q::ONE, Q::ONE + &eps);
        let b = Vector2::new(Q::ZERO, eps.clone());
        assert_eq!(a.exact_determinant()?, eps);
        let x = a.exact_solve(&b)?;
        assert_eq!(x, Vector2::new(-Q::ONE, Q::ONE));
        check_solution(&a, &x, &b, 2);
        Ok(())
    }

    #[test]
    fn empty_and_scalar() -> Result<(), Box<dyn std::error::Error>> {
        let a = DMatrix::from_element(0, 0, Q::ZERO);
        let b = DVector::from_vec(vec![]);
        assert_eq!(a.exact_determinant()?, Q::ONE);
        assert_eq!(a.exact_solve(&b)?, b);
        let a = DMatrix::from_element(1, 1, Q::new(-3, 5)?);
        let b = DVector::from_vec(vec![Q::new(7, 2)?]);
        assert_eq!(a.exact_determinant()?, Q::new(-3, 5)?);
        let x = a.exact_solve(&b)?;
        assert_eq!(x[0], Q::new(-35, 6)?);
        check_solution(&a, &x, &b, 1);
        Ok(())
    }

    #[test]
    fn shapes_before_pivot_search() -> Result<(), SolveError> {
        let a = DMatrix::from_element(2, 3, Q::ZERO);
        let b = DVector::from_vec(vec![]);
        let error = SolveError::NonSquare {
            rows: 2,
            columns: 3,
        };
        assert_eq!(a.exact_determinant(), Err(error.clone()));
        assert_eq!(a.exact_solve(&b), Err(error));
        let a = Matrix2::new(Q::ZERO, Q::ONE, Q::ZERO, Q::ONE);
        assert_eq!(
            a.exact_solve(&b),
            Err(SolveError::Length {
                expected: 2,
                actual: 0
            })
        );
        assert_eq!(a.exact_determinant()?, Q::ZERO);
        assert_eq!(
            a.exact_solve(&Vector2::new(Q::ONE, Q::ONE)),
            Err(SolveError::Singular { column: 0 })
        );
        Ok(())
    }
}
