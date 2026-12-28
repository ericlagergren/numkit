//! Exact ridge fits against Cramer's rule, stationarity and augmented designs.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::Rational as Q;
use numkit_arrays::{ExactLeastSquares, ExactRidge, FitError, RidgeError, RidgeFit};

type Test = Result<(), Box<dyn std::error::Error>>;

fn q(n: i128) -> Q {
    Q::from_integer(n)
}
const X: [[i128; 3]; 6] = [
    [1, 2, 1],
    [1, 0, 3],
    [1, 1, 4],
    [1, 4, -1],
    [1, 5, 1],
    [1, 1, 1],
];
const Y: [i128; 6] = [3, 5, 0, 7, 4, 90];

fn weights() -> [Q; 6] {
    [(1, 3), (2, 3), (0, 1), (3, 2), (1, 1), (0, 1)].map(|(n, d)| Q::new(n, d).unwrap())
}

fn penalties() -> [Q; 3] {
    [Q::ZERO, Q::new(2, 5).unwrap(), Q::new(3, 7).unwrap()]
}

fn verify<V>(fit: &RidgeFit<V>, beta: &[Q]) -> Test {
    // Python Fraction reference from signed 3x3 determinants.
    assert_eq!(
        beta,
        [
            Q::new(917743, 125237)?,
            Q::new(-7695, 17891)?,
            Q::new(-17536, 17891)?
        ]
    );
    assert_eq!(fit.active_rows, 4);
    assert_eq!(fit.residual_sum_squares, Q::new(5840675032, 2240615167)?);
    assert_eq!(fit.penalty, Q::new(1088330358, 2240615167)?);
    assert_eq!(fit.objective(), Q::new(387290, 125237)?);

    // Verify the data residuals and every first-order condition without
    // using the shortcut based on the optimized objective.
    let mut rss = Q::ZERO;
    let mut normal = [const { Q::ZERO }; 3];
    for ((row, y), weight) in X.into_iter().zip(Y).zip(weights()) {
        let fitted: Q = row.iter().zip(beta).map(|(&x, b)| q(x) * b).sum();
        let residual = q(y) - fitted;
        rss += &weight * &residual * &residual;
        for (n, x) in normal.iter_mut().zip(row) {
            *n += &weight * q(x) * &residual;
        }
    }
    assert_eq!(rss, fit.residual_sum_squares);
    for ((gradient, b), lambda) in normal.into_iter().zip(beta).zip(penalties()) {
        assert_eq!(gradient, lambda * b);
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};

    use super::{
        ExactLeastSquares, ExactRidge, FitError, Q, RidgeError, Test, X, Y, penalties, q, verify,
        weights,
    };

    #[test]
    fn strided_views_and_explicit_pseudo_observations() -> Test {
        let x = arr2(&X).mapv(q);
        let y = arr1(&Y).mapv(q);
        let fit = x.slice(s![..;-1,..]).exact_weighted_ridge(
            &y.slice(s![..;-1]),
            weights().iter().rev(),
            &penalties(),
        )?;
        verify(&fit, fit.coefficients.as_slice().unwrap())?;

        let mut rows = X.to_vec();
        rows.extend([[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        let mut targets = Y.to_vec();
        targets.extend([0; 3]);
        let mut frequencies = weights().to_vec();
        frequencies.extend(penalties());
        let augmented = arr2(&rows)
            .mapv(q)
            .exact_weighted_least_squares(&arr1(&targets).mapv(q), &frequencies)?;
        assert_eq!(augmented.coefficients, fit.coefficients);
        assert_eq!(augmented.residual_sum_squares, fit.objective());
        assert_eq!(augmented.active_rows, fit.active_rows + 2);
        Ok(())
    }

    #[test]
    fn intercept_penalties_and_zero_penalty_equivalence() -> Test {
        let x = arr2(&[[1, 0], [1, 1], [1, 2]]).mapv(q);
        let y = arr1(&[1, 3, 5]).mapv(q);
        let free = x.exact_ridge(&y, &[0, 2].map(q))?;
        assert_eq!(free.coefficients, arr1(&[2, 1].map(q)));
        assert_eq!(
            (free.objective(), free.residual_sum_squares, free.penalty),
            (q(4), q(2), q(2))
        );
        let shrunk = x.exact_ridge(&y, &[1, 2].map(q))?;
        assert_eq!(
            shrunk.coefficients,
            arr1(&[Q::new(24, 19)?, Q::new(25, 19)?])
        );
        assert_eq!(shrunk.objective(), Q::new(124, 19)?);
        let unpenalized = x.exact_ridge(&y, &[0, 0].map(q))?;
        let ols = x.exact_least_squares(&y)?;
        assert_eq!(unpenalized.coefficients, ols.coefficients);
        assert_eq!(unpenalized.penalty, Q::ZERO);
        assert_eq!(unpenalized.residual_sum_squares, ols.residual_sum_squares);
        Ok(())
    }

    #[test]
    fn validation_and_empty_shapes() -> Test {
        let x = Array2::from_elem((2, 2), Q::ONE);
        let y = arr1(&[3, 4].map(q));
        assert_eq!(
            x.exact_ridge(&y, &[Q::ONE]),
            Err(RidgeError::PenaltyCount {
                columns: 2,
                penalties: 1
            })
        );
        assert_eq!(
            x.exact_ridge(&y, &[1, -2].map(q)),
            Err(RidgeError::NegativePenalty(1))
        );
        assert_eq!(
            x.exact_weighted_ridge(&y, &[-1, 1].map(q), &[1, 2].map(q)),
            Err(RidgeError::Fit(FitError::NegativeWeight(0)))
        );
        assert!(matches!(
            x.exact_weighted_ridge(&y, &[Q::ONE], &[1, 2].map(q)),
            Err(RidgeError::Fit(FitError::Length { weights: 1, .. }))
        ));
        assert_eq!(
            x.exact_ridge(&y, &[0, 0].map(q)),
            Err(RidgeError::Fit(FitError::RankDeficient))
        );
        let zero = x.exact_weighted_ridge(&y, &[0, 0].map(q), &[1, 2].map(q))?;
        assert_eq!(zero.coefficients, arr1(&[0, 0].map(q)));
        assert_eq!(zero.objective(), Q::ZERO);
        assert_eq!(zero.active_rows, 0);

        let empty = Array2::from_elem((0, 2), Q::ZERO);
        let fit = empty.exact_ridge(&Array1::from_vec(Vec::new()), &[1, 2].map(q))?;
        assert_eq!(fit.coefficients, zero.coefficients);
        let no_columns = Array2::from_elem((2, 0), Q::ZERO);
        let fit = no_columns.exact_ridge(&y, &[])?;
        assert!(fit.coefficients.is_empty());
        assert_eq!(fit.objective(), q(25));
        assert_eq!(fit.penalty, Q::ZERO);
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix2, Vector2};

    use super::{
        ExactLeastSquares, ExactRidge, FitError, Q, RidgeError, Test, X, Y, penalties, q, verify,
        weights,
    };

    #[test]
    fn strided_design_and_rescaling() -> Test {
        let padded = DMatrix::from_fn(12, 6, |i, j| q(X[i / 2][j / 2]));
        let x = padded.view_with_steps((0, 1), (6, 3), (1, 1));
        let y = DVector::from_fn(6, |i, _| q(Y[i]));
        let fit = x.exact_weighted_ridge(&y, &weights(), &penalties())?;
        verify(&fit, fit.coefficients.as_slice())?;
        let scaled = x.exact_weighted_ridge(
            &y,
            &weights().map(|w| q(11) * w),
            &penalties().map(|p| q(11) * p),
        )?;
        assert_eq!(scaled.coefficients, fit.coefficients);
        assert_eq!(scaled.objective(), q(11) * fit.objective());
        assert_eq!(scaled.penalty, q(11) * fit.penalty);
        assert_eq!(
            scaled.residual_sum_squares,
            q(11) * fit.residual_sum_squares
        );
        Ok(())
    }

    #[test]
    fn more_columns_than_rows_and_unpenalized_nullspace() -> Test {
        let x = DMatrix::from_element(1, 3, Q::ONE);
        let y = DVector::from_element(1, q(12));
        assert_eq!(x.exact_least_squares(&y), Err(FitError::RankDeficient));
        let fit = x.exact_ridge(&y, &[1, 2, 3].map(q))?;
        assert_eq!(
            fit.coefficients.as_slice(),
            [72, 36, 24].map(|n| Q::new(n, 17).unwrap())
        );
        assert_eq!(fit.residual_sum_squares, Q::new(5184, 289)?);
        assert_eq!(fit.penalty, Q::new(9504, 289)?);
        assert_eq!(fit.objective(), Q::new(864, 17)?);
        let free = x.exact_ridge(&y, &[0, 1, 1].map(q))?;
        assert_eq!(free.coefficients.as_slice(), [12, 0, 0].map(q));
        assert_eq!(free.objective(), Q::ZERO);
        assert_eq!(
            x.exact_ridge(&y, &[0, 0, 1].map(q)),
            Err(RidgeError::Fit(FitError::RankDeficient))
        );
        let many = DMatrix::from_element(5, 3, Q::ONE);
        let target = DVector::from_element(5, q(12));
        assert_eq!(
            many.exact_ridge(&target, &[0, 0, 1].map(q)),
            Err(RidgeError::Fit(FitError::RankDeficient))
        );
        Ok(())
    }

    #[test]
    fn integer_replication_and_exact_tiny_penalties() -> Test {
        let x = Matrix2::new(q(1), q(0), q(1), q(2));
        let y = Vector2::new(q(3), q(7));
        let expanded = DMatrix::from_row_slice(3, 2, &[1, 0, 1, 2, 1, 2].map(q));
        let target = DVector::from_vec(vec![q(3), q(7), q(7)]);
        let penalties = [Q::ZERO, q(10).checked_powi(-400)?];
        let fit = x.exact_weighted_ridge(&y, &[1, 2].map(q), &penalties)?;
        let repeated = expanded.exact_ridge(&target, &penalties)?;
        assert_eq!(fit.coefficients, repeated.coefficients);
        assert_eq!(fit.objective(), repeated.objective());
        assert_eq!(fit.active_rows, 2);
        assert_eq!(repeated.active_rows, 3);
        assert!(fit.residual_sum_squares > Q::ZERO && fit.penalty > Q::ZERO);
        let unpenalized = x.exact_weighted_ridge(&y, &[1, 2].map(q), &[0, 0].map(q))?;
        let ols = x.exact_weighted_least_squares(&y, &[1, 2].map(q))?;
        assert_eq!(unpenalized.coefficients, ols.coefficients);
        assert_eq!(unpenalized.objective(), ols.residual_sum_squares);
        Ok(())
    }
}
