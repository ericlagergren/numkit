//! Ridge leverage by response perturbation and literal row deletion.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::Rational as Q;
use numkit_arrays::{ExactRidge, ExactRidgeDiagnostics, FitError, RidgeError};

type Test = Result<(), Box<dyn std::error::Error>>;

fn q(n: i128) -> Q {
    Q::from_integer(n)
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};

    use super::{ExactRidge, ExactRidgeDiagnostics, FitError, Q, RidgeError, Test, q};

    #[test]
    fn one_essential_row_and_one_zero_weight() -> Test {
        let x = arr2(&[[1, 0], [0, 1], [0, 1], [1, 1]]).mapv(q);
        let y = arr1(&[6, 3, 5, 100]).mapv(q);
        let weights = [1, 1, 1, 0].map(q);
        // Reverse the input order. Deleting the fourth logical row
        // leaves no observations of the first design column.
        let d = x.slice(s![..;-1,..]).exact_weighted_ridge_diagnostics(
            &y.slice(s![..;-1]),
            weights.iter().rev(),
            &[0, 0].map(q),
        )?;
        assert_eq!(d.fit.coefficients, arr1(&[6, 4].map(q)));
        assert_eq!(d.effective_degrees_of_freedom, q(2));
        assert_eq!(d.weighted_press, None);
        assert_eq!(d.rows[0].leverage, Q::ZERO);
        assert_eq!(d.rows[0].leave_one_out_residual, Some(q(90)));
        assert_eq!(d.rows[1].leverage, Q::new(1, 2)?);
        assert_eq!(d.rows[1].leave_one_out_residual, Some(q(2)));
        assert_eq!(d.rows[2].leave_one_out_residual, Some(q(-2)));
        assert_eq!(d.rows[3].residual, Q::ZERO);
        assert_eq!(d.rows[3].leverage, Q::ONE);
        assert_eq!(d.rows[3].leave_one_out_residual, None);
        let tiny = q(10).checked_powi(-400)?;
        let d = x.exact_weighted_ridge_diagnostics(&y, &weights, &[tiny, Q::ZERO])?;
        assert!(d.rows[0].leverage < Q::ONE);
        assert_eq!(d.rows[0].leave_one_out_residual, Some(q(6)));
        assert_eq!(d.weighted_press, Some(q(44)));
        Ok(())
    }

    #[test]
    fn empty_inputs_and_fit_failures() -> Test {
        let x = Array2::from_elem((3, 0), Q::ZERO);
        let y = arr1(&[3, 4, 5].map(q));
        let d = x.exact_ridge_diagnostics(&y, &[])?;
        assert_eq!(d.effective_degrees_of_freedom, Q::ZERO);
        assert_eq!(d.weighted_press, Some(q(50)));
        for (row, z) in d.rows.iter().zip(&y) {
            assert_eq!(row.leverage, Q::ZERO);
            assert_eq!(row.leave_one_out_residual.as_ref(), Some(z));
        }
        let x = Array2::from_elem((0, 2), Q::ZERO);
        let empty = Array1::from_vec(Vec::new());
        let d = x.exact_ridge_diagnostics(&empty, &[1, 2].map(q))?;
        assert!(d.rows.is_empty());
        assert_eq!(d.weighted_press, Some(Q::ZERO));
        assert_eq!(d.effective_degrees_of_freedom, Q::ZERO);
        assert_eq!(
            x.exact_ridge_diagnostics(&empty, &[1, 0].map(q)),
            Err(RidgeError::Fit(FitError::RankDeficient))
        );
        assert!(matches!(
            x.exact_ridge_diagnostics(&y, &[1, 2].map(q)),
            Err(RidgeError::Fit(FitError::Length { responses: 3, .. }))
        ));
        assert_eq!(
            x.exact_ridge_diagnostics(&empty, &[1, -1].map(q)),
            Err(RidgeError::NegativePenalty(1))
        );
        Ok(())
    }

    #[test]
    fn compare_explicit_refits_and_response_perturbations() -> Test {
        let mut seed = 435u32;
        let mut value = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            q(i128::from(seed % 9) - 4)
        };
        for n in 1..=6 {
            for p in 1..=4 {
                let x = Array2::from_shape_fn((n, p), |_| value());
                let y = Array1::from_shape_fn(n, |_| value());
                let weights = (0..n)
                    .map(|i| Q::new(i as i128 % 4, 3))
                    .collect::<Result<Vec<_>, _>>()?;
                for penalized in 0..=p {
                    let penalties = (0..p)
                        .map(|j| {
                            if j < penalized {
                                q((j + 1) as i128)
                            } else {
                                Q::ZERO
                            }
                        })
                        .collect::<Vec<_>>();
                    let fit = x.exact_weighted_ridge(&y, &weights, &penalties);
                    let report = x.exact_weighted_ridge_diagnostics(&y, &weights, &penalties);
                    let Ok(fit) = fit else {
                        assert_eq!(report, Err(RidgeError::Fit(FitError::RankDeficient)));
                        continue;
                    };
                    let d = report?;
                    assert_eq!(fit, d.fit);
                    let mut press = Some(Q::ZERO);
                    let mut trace = Q::ZERO;
                    for (i, row) in d.rows.iter().enumerate() {
                        let predict = |b: &Array1<Q>| -> Q {
                            x.row(i).iter().zip(b).map(|(a, c)| a * c).sum()
                        };
                        let prediction = predict(&fit.coefficients);
                        assert_eq!(row.residual, &y[i] - &prediction);
                        let mut changed = y.clone();
                        changed[i] += Q::ONE;
                        let perturbed = x.exact_weighted_ridge(&changed, &weights, &penalties)?;
                        assert_eq!(row.leverage, predict(&perturbed.coefficients) - prediction);
                        assert!(row.leverage >= Q::ZERO && row.leverage <= Q::ONE);
                        trace += &row.leverage;

                        let mut remaining = weights.clone();
                        remaining[i] = Q::ZERO;
                        match x.exact_weighted_ridge(&y, &remaining, &penalties) {
                            Ok(reduced) => {
                                let e = &y[i] - predict(&reduced.coefficients);
                                assert_eq!(row.leave_one_out_residual.as_ref(), Some(&e));
                                if let Some(total) = &mut press {
                                    *total += &weights[i] * &e * &e;
                                }
                            }
                            Err(RidgeError::Fit(FitError::RankDeficient)) => {
                                assert_eq!(row.leverage, Q::ONE);
                                assert_eq!(row.leave_one_out_residual, None);
                                press = None;
                            }
                            Err(error) => return Err(error.into()),
                        }
                    }
                    assert_eq!(d.weighted_press, press);
                    assert_eq!(d.effective_degrees_of_freedom, trace);
                }
            }
        }
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix2, Vector2};

    use super::{ExactRidge, ExactRidgeDiagnostics, FitError, Q, RidgeError, Test, q};

    #[test]
    fn deleting_an_observation_removes_its_whole_weight() -> Test {
        let padded = DMatrix::from_element(6, 2, Q::ONE);
        let x = padded.view_with_steps((0, 1), (3, 1), (1, 0));
        let y = DVector::from_vec([2, 4, 100].map(q).to_vec());
        let weights = [1, 3, 0].map(q);
        let d = x.exact_weighted_ridge_diagnostics(&y, &weights, &[Q::ZERO])?;
        assert_eq!(d.fit, x.exact_weighted_ridge(&y, &weights, &[Q::ZERO])?);
        assert_eq!(d.fit.coefficients[0], Q::new(7, 2)?);
        assert_eq!(d.rows[0].leverage, Q::new(1, 4)?);
        assert_eq!(d.rows[1].leverage, Q::new(3, 4)?);
        assert_eq!(d.rows[2].leverage, Q::ZERO);
        assert_eq!(d.rows[0].leave_one_out_residual, Some(q(-2)));
        assert_eq!(d.rows[1].leave_one_out_residual, Some(q(2)));
        assert_eq!(d.rows[2].leave_one_out_residual, Some(Q::new(193, 2)?));
        assert_eq!(d.effective_degrees_of_freedom, Q::ONE);
        assert_eq!(d.weighted_press, Some(q(16)));
        Ok(())
    }

    #[test]
    fn saturated_and_penalized_diagonal() -> Test {
        let x = Matrix2::new(Q::ONE, Q::ZERO, Q::ZERO, q(2));
        let y = Vector2::new(q(3), q(-4));
        let d = x.exact_ridge_diagnostics(&y, &[0, 0].map(q))?;
        assert!(
            d.rows
                .iter()
                .all(|r| r.leverage == Q::ONE && r.leave_one_out_residual.is_none())
        );
        assert_eq!(d.weighted_press, None);
        let d = x.exact_ridge_diagnostics(&y, &[1, 1].map(q))?;
        assert_eq!(d.rows[0].leverage, Q::new(1, 2)?);
        assert_eq!(d.rows[1].leverage, Q::new(4, 5)?);
        assert_eq!(d.effective_degrees_of_freedom, Q::new(13, 10)?);
        assert_eq!(d.weighted_press, Some(q(25)));
        assert_eq!(
            x.exact_weighted_ridge_diagnostics(&y, &[-1, 1].map(q), &[1, 1].map(q)),
            Err(RidgeError::Fit(FitError::NegativeWeight(0)))
        );
        assert!(matches!(
            x.exact_weighted_ridge_diagnostics(&y, &[Q::ONE], &[1, 1].map(q)),
            Err(RidgeError::Fit(FitError::Length { weights: 1, .. }))
        ));
        Ok(())
    }
}
