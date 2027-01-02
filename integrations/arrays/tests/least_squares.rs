//! Full-rank exact fits, checked against SymPy and row replication.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::Rational as Q;
use numkit_arrays::{ExactLeastSquares, FitError};

type Test = Result<(), Box<dyn std::error::Error>>;

const DESIGN: [[i128; 3]; 6] = [
    [1, 2, 1],
    [1, 0, 3],
    [1, 1, 4],
    [1, 4, -1],
    [1, 5, 1],
    [1, 1, 1],
];
const Y: [i128; 6] = [3, 5, 0, 7, 4, 90];

fn rational_weights() -> [Q; 6] {
    [(1, 3), (2, 3), (0, 1), (3, 2), (1, 1), (0, 1)].map(|(a, b)| Q::new(a, b).unwrap())
}

fn reference() -> [Q; 3] {
    // SymPy, (X.T * W * X).inv() * X.T * W * y for rational weights.
    [(652, 85), (-131, 255), (-281, 255)].map(|(a, b)| Q::new(a, b).unwrap())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};

    use super::{DESIGN, ExactLeastSquares, FitError, Q, Test, Y, rational_weights, reference};

    #[test]
    fn weighted_and_unit_fits_of_reversed_views() -> Test {
        let x = arr2(&DESIGN).mapv(Q::from_integer);
        let y = arr1(&Y).mapv(Q::from_integer);
        let xr = x.slice(s![..;-1,..]);
        let yr = y.slice(s![..;-1]);
        let weights = rational_weights();
        let fit = xr.exact_weighted_least_squares(&yr, weights.iter().rev())?;
        assert_eq!(fit.coefficients, arr1(&reference()));
        assert_eq!(fit.residual_sum_squares, Q::new(216, 85)?);
        assert_eq!(fit.active_rows, 4);
        let ols = xr.exact_least_squares(&yr)?;
        assert_eq!(
            ols.coefficients,
            arr1(&[32088, -6304, -6485].map(|v| Q::new(v, 479).unwrap()))
        );
        assert_eq!(ols.residual_sum_squares, Q::new(2018430, 479)?);
        // Weighted residual is orthogonal to each column.
        for j in 0..3 {
            let mut dot = Q::ZERO;
            for i in 0..6 {
                let prediction: Q = (0..3).map(|k| &x[(i, k)] * &fit.coefficients[k]).sum();
                dot += &weights[i] * &x[(i, j)] * (&y[i] - prediction);
            }
            assert_eq!(dot, Q::ZERO);
        }
        Ok(())
    }

    #[test]
    fn integer_frequencies_match_explicit_replication() -> Test {
        let rows = [0, 1, 1, 3, 3, 3, 4];
        let expanded = Array2::from_shape_fn((7, 3), |(i, j)| Q::from_integer(DESIGN[rows[i]][j]));
        let target = Array1::from_shape_fn(7, |i| Q::from_integer(Y[rows[i]]));
        let x = arr2(&DESIGN).mapv(Q::from_integer);
        let y = arr1(&Y).mapv(Q::from_integer);
        let fit = x.exact_weighted_least_squares(&y, &[1, 2, 0, 3, 1, 0].map(Q::from_integer))?;
        let repeated = expanded.exact_least_squares(&target)?;
        assert_eq!(fit.coefficients, repeated.coefficients);
        assert_eq!(fit.residual_sum_squares, repeated.residual_sum_squares);
        assert_eq!(fit.active_rows, 4);
        assert_eq!(repeated.active_rows, 7);
        Ok(())
    }

    #[test]
    fn zero_columns_rank_and_lengths() -> Test {
        let y = arr1(&[3, 4].map(Q::from_integer));
        let x = Array2::from_elem((2, 0), Q::ZERO);
        let fit = x.exact_least_squares(&y)?;
        assert!(fit.coefficients.is_empty());
        assert_eq!(fit.residual_sum_squares, Q::from_integer(25));
        let a = Array2::from_elem((2, 2), Q::ONE);
        assert_eq!(a.exact_least_squares(&y), Err(FitError::RankDeficient));
        assert!(matches!(
            a.exact_weighted_least_squares(&y, &[-Q::ONE]),
            Err(FitError::Length { weights: 1, .. })
        ));
        assert_eq!(
            a.exact_weighted_least_squares(&y, &[Q::ONE, -Q::ONE]),
            Err(FitError::NegativeWeight(1))
        );
        assert_eq!(
            Array2::from_elem((2, 3), Q::ONE).exact_least_squares(&y),
            Err(FitError::RankDeficient)
        );
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix2, Vector2};

    use super::{DESIGN, ExactLeastSquares, FitError, Q, Test, Y, rational_weights, reference};

    #[test]
    fn rational_solution_in_strided_design() -> Test {
        let padded = DMatrix::from_fn(12, 6, |i, j| Q::from_integer(DESIGN[i / 2][j / 2]));
        let x = padded.view_with_steps((0, 1), (6, 3), (1, 1));
        let y = DVector::from_fn(6, |i, _| Q::from_integer(Y[i]));
        let weights = rational_weights();
        let fit = x.exact_weighted_least_squares(&y, &weights)?;
        assert_eq!(fit.coefficients.as_slice(), reference());
        assert_eq!(fit.residual_sum_squares, Q::new(216, 85)?);
        let scaled = weights.map(|q| q * Q::from_integer(11));
        let other = x.exact_weighted_least_squares(&y, &scaled)?;
        assert_eq!(other.coefficients, fit.coefficients);
        assert_eq!(
            other.residual_sum_squares,
            Q::from_integer(11) * fit.residual_sum_squares
        );
        Ok(())
    }

    #[test]
    fn near_singularity_is_distinct_from_rank_loss() -> Test {
        let tiny = Q::from_integer(10).checked_powi(-400)?;
        let x = Matrix2::new(Q::ONE, Q::ONE, Q::ONE, Q::ONE + &tiny);
        let y = Vector2::new(Q::ZERO, tiny);
        let fit = x.exact_least_squares(&y)?;
        assert_eq!(fit.coefficients.as_slice(), [-Q::ONE, Q::ONE]);
        assert_eq!(fit.residual_sum_squares, Q::ZERO);
        assert_eq!(
            x.exact_weighted_least_squares(&y, &[Q::ONE, Q::ZERO]),
            Err(FitError::RankDeficient)
        );
        assert!(matches!(
            x.exact_least_squares(&DVector::from_element(1, Q::ZERO)),
            Err(FitError::Length { responses: 1, .. })
        ));
        Ok(())
    }
}
