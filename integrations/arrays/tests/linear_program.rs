//! Check each alternative against the signed, untransformed inputs.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::Rational as Q;
use numkit_arrays::{ExactLinearProgram, LinearProgram, LpCertificate, LpError};

fn q(x: i128) -> Q {
    Q::from_integer(x)
}
fn dot(a: &[Q], b: &[Q]) -> Q {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn verify(
    a: &(impl ExactLinearProgram + Index<(usize, usize), Output = Q>),
    b: &[Q],
    c: &[Q],
    budget: usize,
) -> LinearProgram {
    let result = a.exact_maximize(b, c, budget).unwrap();
    assert!(result.pivots <= budget);
    let (m, n) = (b.len(), c.len());
    let row = |i, x: &[Q]| -> Q { (0..n).map(|j| &a[(i, j)] * &x[j]).sum() };
    let column = |j, y: &[Q]| -> Q { (0..m).map(|i| &a[(i, j)] * &y[i]).sum() };
    let nonnegative = |x: &[Q], size| {
        assert_eq!(x.len(), size);
        assert!(x.iter().all(|v| v >= &Q::ZERO));
    };
    match &result.certificate {
        LpCertificate::Optimal {
            solution,
            objective,
            slack,
            dual,
            dual_slack,
        } => {
            nonnegative(solution, n);
            nonnegative(slack, m);
            nonnegative(dual, m);
            nonnegative(dual_slack, n);
            for i in 0..m {
                assert_eq!(row(i, solution) + &slack[i], b[i]);
            }
            for j in 0..n {
                assert_eq!(column(j, dual) - &dual_slack[j], c[j]);
            }
            assert_eq!(dot(slack, dual), Q::ZERO);
            assert_eq!(dot(solution, dual_slack), Q::ZERO);
            assert_eq!(dot(c, solution), *objective);
            assert_eq!(dot(b, dual), *objective);
        }
        LpCertificate::Infeasible { multipliers: y } => {
            nonnegative(y, m);
            for j in 0..n {
                assert!(column(j, y) >= Q::ZERO);
            }
            assert_eq!(dot(b, y), -Q::ONE);
        }
        LpCertificate::Unbounded { point, ray } => {
            nonnegative(point, n);
            nonnegative(ray, n);
            for (i, bound) in b.iter().enumerate() {
                assert!(row(i, point) <= *bound);
                assert!(row(i, ray) <= Q::ZERO);
            }
            assert_eq!(dot(c, ray), Q::ONE);
        }
    }
    result
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};

    use super::{ExactLinearProgram, LpCertificate, LpError, Q, dot, q, verify};

    #[test]
    fn signed_duplicate_rows_and_cleanup_budget() {
        // x ≤ 1 and x ≥ 1. The ratio tie removes the first slack,
        // leaving a zero artificial that requires a negative pivot.
        let a = arr2(&[[1], [-1]]).mapv(q);
        let b = [q(1), q(-1)];
        for pivots in 0..3 {
            assert_eq!(
                a.exact_maximize(&b, &[Q::ONE], pivots),
                Err(LpError::PivotLimit { pivots })
            );
        }
        assert_eq!(verify(&a, &b, &[Q::ZERO], 2).pivots, 2);
        // With a positive objective, one further degenerate phase-two
        // pivot exchanges the slacks and certifies optimality.
        assert_eq!(verify(&a, &b, &[Q::ONE], 3).pivots, 3);
        let a = arr2(&[[1], [-1], [-1], [0], [2]]).mapv(q);
        let b = [1, -1, -1, 0, 2].map(q);
        let r = verify(&a, &b, &[q(-2)], 20);
        let LpCertificate::Optimal {
            solution,
            objective,
            ..
        } = r.certificate
        else {
            panic!()
        };
        assert_eq!(solution, [Q::ONE]);
        assert_eq!(objective, q(-2));
    }

    #[test]
    fn beale_cycling_example_uses_bland_ties() {
        let mut padded = Array2::from_elem((6, 8), Q::ZERO);
        padded
            .slice_mut(s![..;2,..;2])
            .assign(&arr2(&[[1, -11, -5, 18], [1, -3, -1, 2], [1, 0, 0, 0]]).mapv(q));
        let a = padded.slice(s![..;2,..;2]);
        let b = [0, 0, 1].map(q);
        let c = [10, -57, -9, -24].map(q);
        let r = verify(&a, &b, &c, 7);
        assert_eq!(r.pivots, 7);
        let LpCertificate::Optimal {
            solution,
            objective,
            ..
        } = r.certificate
        else {
            panic!()
        };
        assert_eq!(solution, [1, 0, 1, 0].map(q));
        assert_eq!(objective, Q::ONE);
        assert_eq!(
            a.exact_maximize(&b, &c, 6),
            Err(LpError::PivotLimit { pivots: 6 })
        );
    }

    #[test]
    fn normalized_farkas_and_improving_ray() {
        let a = arr2(&[[1], [-1]]).mapv(q);
        let result = verify(&a, &[q(1), q(-4)], &[q(3)], 10);
        let LpCertificate::Infeasible { multipliers } = result.certificate else {
            panic!()
        };
        assert_eq!(multipliers, [Q::new(1, 3).unwrap(), Q::new(1, 3).unwrap()]);
        // The improving column is a slack, so the nonzero original
        // direction must be read from the basic rows.
        let a = arr2(&[[-2, 0], [0, 1]]).mapv(q);
        let result = verify(&a, &[q(-4), q(3)], &[q(4), q(2)], 10);
        let LpCertificate::Unbounded { point, ray } = result.certificate else {
            panic!()
        };
        assert_eq!(point, [q(2), q(3)]);
        assert_eq!(ray, [Q::new(1, 4).unwrap(), Q::ZERO]);
    }

    // Intersect all pairs of bounding lines including the axes.
    fn best_vertex(a: &Array2<Q>, b: &[Q], c: &[Q]) -> Option<Q> {
        let mut lines: Vec<_> = b
            .iter()
            .enumerate()
            .map(|(i, z)| (a[(i, 0)].clone(), a[(i, 1)].clone(), z.clone()))
            .collect();
        lines.push((-Q::ONE, Q::ZERO, Q::ZERO));
        lines.push((Q::ZERO, -Q::ONE, Q::ZERO));
        let mut best = None;
        for (i, (u, v, w)) in lines.iter().enumerate() {
            for (p, r, s) in &lines[..i] {
                let det = u * r - v * p;
                if det == Q::ZERO {
                    continue;
                }
                let x = (w * r - v * s) / &det;
                let y = (u * s - w * p) / &det;
                if lines.iter().all(|(l, m, z)| l * &x + m * &y <= *z) {
                    best = best.max(Some(dot(&[x, y], c)));
                }
            }
        }
        best
    }

    #[test]
    fn bounded_grid_against_intersections() {
        for x in -2..=2 {
            for y in -2..=2 {
                let a = arr2(&[[1, 0], [0, 1], [x, y], [-2, 1]]).mapv(q);
                for z in -2..=2 {
                    let b = [q(3), q(2), Q::new(z, 3).unwrap(), q(-1)];
                    for c in [[1, 1], [-1, -2], [2, -1], [0, 0]] {
                        let c = c.map(q);
                        let best = best_vertex(&a, &b, &c);
                        let r = verify(&a, &b, &c, 32);
                        match r.certificate {
                            LpCertificate::Optimal { objective, .. } => {
                                assert_eq!(best, Some(objective))
                            }
                            LpCertificate::Infeasible { .. } => assert_eq!(best, None),
                            LpCertificate::Unbounded { .. } => panic!(),
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn zero_dimensions_and_shape_errors() {
        let z = Array2::from_elem((0, 0), Q::ZERO);
        assert!(matches!(
            verify(&z, &[], &[], 0).certificate,
            LpCertificate::Optimal { .. }
        ));
        let empty = Array2::from_elem((0, 2), Q::ZERO);
        assert!(matches!(
            verify(&empty, &[], &[q(-1), q(1)], 0).certificate,
            LpCertificate::Unbounded { .. }
        ));
        let no_variables = Array2::from_elem((2, 0), Q::ZERO);
        assert!(matches!(
            verify(&no_variables, &[q(2), q(-1)], &[], 0).certificate,
            LpCertificate::Infeasible { .. }
        ));
        assert!(matches!(
            verify(&no_variables, &[q(1), q(0)], &[], 0).certificate,
            LpCertificate::Optimal { .. }
        ));
        assert_eq!(
            empty.exact_maximize(&[Q::ONE], &[], 0),
            Err(LpError::Shape {
                rows: 0,
                columns: 2,
                rhs: 1,
                objective: 0
            })
        );
    }

    #[test]
    fn past_old_dimension_and_arithmetic_limits() {
        let side = Array2::from_elem((32, 32), Q::ZERO);
        let v = vec![Q::ZERO; 32];
        assert_eq!(verify(&side, &v, &v, 4096).pivots, 0);
        assert_eq!(verify(&side, &v, &v, 4097).pivots, 0);
        let wide = Array2::from_elem((0, 33), Q::ZERO);
        let r_wide = verify(&wide, &[], &vec![Q::ONE; 33], 1);
        assert!(matches!(
            r_wide.certificate,
            LpCertificate::Unbounded { .. }
        ));
        let mut power = Q::ONE;
        for _ in 0..511 {
            power = &power + &power;
        }
        let large_input = &power + &power;
        for value in [Q::ONE / &large_input, large_input] {
            let r = verify(&arr2(&[[value.clone()]]), &[Q::ONE], &[Q::ONE], 1);
            let LpCertificate::Optimal { objective, .. } = r.certificate else {
                panic!()
            };
            assert_eq!(objective, Q::ONE / value);
        }
        // x₀ ≤ 1, xᵢ ≤ 2⁵¹¹ xᵢ₋₁. The optimum gains 511 bits per row.
        for (n, expected_bits) in [(17, 8177), (18, 8688)] {
            let a = Array2::from_shape_fn((n, n), |(i, j)| {
                if i == j {
                    Q::ONE
                } else if i == j + 1 {
                    -&power
                } else {
                    Q::ZERO
                }
            });
            let mut b = vec![Q::ZERO; n];
            let mut c = vec![Q::ZERO; n];
            b[0] = Q::ONE;
            c[n - 1] = Q::ONE;
            let r = verify(&a, &b, &c, 32);
            let LpCertificate::Optimal { objective, .. } = r.certificate else {
                panic!()
            };
            assert_eq!(objective.numerator().bits(), expected_bits);
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3x2};

    use super::{ExactLinearProgram, LpCertificate, LpError, Q, q, verify};

    #[test]
    fn static_dynamic_and_zero_axes() {
        let a = Matrix3x2::from_row_slice(&[2, 1, 1, 2, -1, 0].map(q));
        let b = [q(4), q(4), q(-1)];
        let c = [q(1), q(1)];
        let r = verify(&a, &b, &c, 16);
        let LpCertificate::Optimal { objective, .. } = &r.certificate else {
            panic!()
        };
        assert_eq!(*objective, Q::new(8, 3).unwrap());
        let padded = DMatrix::from_fn(5, 4, |i, j| {
            if (1..4).contains(&i) && (1..3).contains(&j) {
                a[(i - 1, j - 1)].clone()
            } else {
                q(-1)
            }
        });
        let view = padded.view((1, 1), (3, 2));
        assert_eq!(verify(&view, &b, &c, 16), r);
        assert_eq!(
            a.exact_maximize(&b, &c, 0),
            Err(LpError::PivotLimit { pivots: 0 })
        );
        let z = DMatrix::from_element(1, 0, Q::ZERO);
        assert!(matches!(
            verify(&z, &[q(-2)], &[], 0).certificate,
            LpCertificate::Infeasible { .. }
        ));
    }
}
