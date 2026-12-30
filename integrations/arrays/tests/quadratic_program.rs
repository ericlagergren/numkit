//! Check optimality on the original constraints and signed costs.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::Rational as Q;
use numkit_arrays::{ExactQuadraticProgram, QpCertificate, QuadraticProgram};

fn q(x: i128) -> Q {
    Q::from_integer(x)
}

fn dot(a: &[Q], b: &[Q]) -> Q {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn verify<H: Index<(usize, usize), Output = Q>>(
    a: &(impl Index<(usize, usize), Output = Q> + ExactQuadraticProgram<H>),
    h: &H,
    c: &[Q],
    b: &[Q],
) -> QuadraticProgram {
    let r = a.exact_minimize(h, c, b, 4096, 16384).unwrap();
    let (m, n) = (b.len(), c.len());
    assert!(r.pivots <= 4096 && r.active_sets <= 14893);
    let column = |j, y: &[Q]| -> Q { (0..m).map(|i| &a[(i, j)] * &y[i]).sum() };
    let check = |x: &[Q], size| {
        assert_eq!(x.len(), size);
        assert!(x.iter().all(|v| v >= &Q::ZERO));
    };
    match &r.certificate {
        QpCertificate::Optimal {
            solution: x,
            objective,
            slack,
            dual: y,
            dual_slack: z,
        } => {
            assert!(r.active_sets > 0);
            check(x, n);
            check(y, m);
            check(z, n);
            check(slack, m);
            for i in 0..m {
                let ax: Q = (0..n).map(|j| &a[(i, j)] * &x[j]).sum();
                assert_eq!(ax + &slack[i], b[i]);
                assert_eq!(&slack[i] * &y[i], Q::ZERO);
            }
            let mut form = Q::ZERO;
            for i in 0..n {
                let hx: Q = (0..n).map(|j| &h[(i, j)] * &x[j]).sum();
                form += &hx * &x[i];
                assert_eq!(hx + &c[i] + column(i, y), z[i]);
                assert_eq!(&x[i] * &z[i], Q::ZERO);
            }
            assert_eq!(objective * q(2), &form + dot(c, x) * q(2));
            assert_eq!(objective * q(2), -form - dot(b, y) * q(2));
        }
        QpCertificate::Infeasible { multipliers: y } => {
            assert_eq!(r.active_sets, 0);
            check(y, m);
            assert_eq!(dot(b, y), -Q::ONE);
            for j in 0..n {
                assert!(column(j, y) >= Q::ZERO);
            }
        }
    }
    r
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit_arrays::{LpError, QpError};

    use super::{ExactQuadraticProgram, Q, QpCertificate, q, verify};

    #[test]
    fn interior_edge_and_mixed_vertex() {
        let h = arr2(&[[4, 1], [1, 2]]).mapv(q);
        let a = arr2(&[[1, 1]]).mapv(q);
        let c = [-4, -3].map(q);
        let interior = verify(&a, &h, &c, &[q(2)]);
        assert_eq!((interior.pivots, interior.active_sets), (0, 1));
        let QpCertificate::Optimal { solution, .. } = interior.certificate else {
            panic!()
        };
        assert_eq!(solution, [Q::new(5, 7).unwrap(), Q::new(8, 7).unwrap()]);
        let edge = verify(&a, &h, &c, &[q(1)]);
        assert_eq!((edge.pivots, edge.active_sets), (0, 2));
        let QpCertificate::Optimal {
            objective, dual, ..
        } = edge.certificate
        else {
            panic!()
        };
        assert_eq!(objective, Q::new(-5, 2).unwrap());
        assert_eq!(dual, [Q::new(3, 2).unwrap()]);
        // x ≥ 1, 2x ≥ 2 and y ≥ 0. Two proportional active normals
        // generate a singular set before an independent support.
        let a = arr2(&[[-1, 0], [-2, 0]]).mapv(q);
        let b = [-1, -2].map(q);
        let c = [1, 2].map(q);
        let vertex = verify(&a, &h, &c, &b);
        assert_eq!(vertex.active_sets, 8);
        assert!(vertex.pivots > 0);
        for active_sets in [0, 1, 7] {
            assert_eq!(
                a.exact_minimize(&h, &c, &b, 10, active_sets),
                Err(QpError::ActiveSetLimit {
                    pivots: vertex.pivots,
                    active_sets
                })
            );
        }
        assert_eq!(
            a.exact_minimize(&h, &c, &b, 0, 8),
            Err(QpError::Feasibility(LpError::PivotLimit { pivots: 0 }))
        );
        let QpCertificate::Optimal {
            solution,
            dual,
            dual_slack,
            ..
        } = vertex.certificate
        else {
            panic!()
        };
        assert_eq!(solution, [q(1), q(0)]);
        assert_eq!(dual, [q(5), q(0)]);
        assert_eq!(dual_slack, [q(0), q(3)]);
    }

    #[test]
    fn last_support_and_exhaustion() {
        let h = Array2::from_shape_fn((6, 6), |(i, j)| if i == j { Q::ONE } else { Q::ZERO });
        let a = Array2::from_elem((10, 6), Q::ZERO);
        let b = vec![Q::ONE; 10];
        let c = vec![Q::ONE; 6];
        // Only the final six bound normals can generate −c.
        let r = verify(&a, &h, &c, &b);
        assert_eq!(r.active_sets, 14893);
        assert_eq!(
            a.exact_minimize(&h, &c, &b, 0, 14892),
            Err(QpError::ActiveSetLimit {
                pivots: 0,
                active_sets: 14892
            })
        );
    }

    #[test]
    fn impossible_and_zero_dimensions() {
        let a = arr2(&[[1], [-1]]).mapv(q);
        let b = [1, -2].map(q);
        let h = arr2(&[[3]]).mapv(q);
        let r = verify(&a, &h, &[Q::ONE], &b);
        assert_eq!(r.active_sets, 0);
        assert_eq!(a.exact_minimize(&h, &[Q::ONE], &b, 8, 0).unwrap(), r);
        let empty = Array2::from_elem((0, 0), Q::ZERO);
        assert_eq!(verify(&empty, &empty, &[], &[]).active_sets, 1);
        let none = Array2::from_elem((1, 0), Q::ZERO);
        assert_eq!(verify(&none, &empty, &[], &[q(-1)]).active_sets, 0);
        let no_rows = Array2::from_elem((0, 1), Q::ZERO);
        let r = verify(&no_rows, &h, &[q(5)], &[]);
        let QpCertificate::Optimal {
            solution,
            dual_slack,
            ..
        } = r.certificate
        else {
            panic!()
        };
        assert_eq!(solution, [Q::ZERO]);
        assert_eq!(dual_slack, [q(5)]);
    }

    #[test]
    fn shape_cost_and_work_validation() {
        let a = arr2(&[[0, 0]]).mapv(q);
        let c = [0, 0].map(q);
        let b = [q(-1)];
        let run = |h| a.exact_minimize(&h, &c, &b, 2, 10);
        assert_eq!(
            run(arr2(&[[1, 1], [0, 1]]).mapv(q)),
            Err(QpError::Asymmetric)
        );
        for h in [
            [[1, 1], [1, 1]],
            [[1, 2], [2, 1]],
            [[0, 0], [0, 0]],
            [[-1, 0], [0, -1]],
        ] {
            assert_eq!(run(arr2(&h).mapv(q)), Err(QpError::NotPositiveDefinite));
        }
        let h = arr2(&[[2, 1], [1, 2]]).mapv(q);
        assert!(matches!(run(a.clone()), Err(QpError::Shape { .. })));
        assert!(matches!(
            a.exact_minimize(&h, &[], &b, 2, 1),
            Err(QpError::Shape { .. })
        ));
        assert!(matches!(
            a.exact_minimize(&h, &c, &[], 2, 1),
            Err(QpError::Shape { .. })
        ));
        for (p, k) in [(4097, 0), (0, 16385)] {
            assert!(!matches!(
                a.exact_minimize(&h, &c, &b, p, k),
                Err(QpError::Limit)
            ));
        }
        for (m, n) in [(11, 2), (0, 7)] {
            let a = Array2::from_elem((m, n), Q::ZERO);
            let h = Array2::from_elem((n, n), Q::ONE);
            assert!(matches!(
                a.exact_minimize(&h, &vec![Q::ONE; n], &vec![Q::ZERO; m], 0, 0),
                Err(QpError::NotPositiveDefinite)
            ));
        }
        let mut large = Q::ONE;
        for _ in 0..511 {
            large = &large + &large;
        }
        let huge = &large + &large;
        // The final pivot is exactly ±2⁻⁵¹¹. Check its sign before
        // feasibility, including when the constraints contradict.
        let near = |delta: Q| arr2(&[[Q::ONE, Q::ONE], [Q::ONE, Q::ONE + delta]]);
        let epsilon = Q::ONE / &large;
        let ok = run(near(epsilon.clone())).unwrap();
        assert!(matches!(ok.certificate, QpCertificate::Infeasible { .. }));
        assert_eq!(run(near(-epsilon)), Err(QpError::NotPositiveDefinite));
        let mut diagonal = arr2(&[[Q::ONE, Q::ZERO], [Q::ZERO, large.clone()]]);
        assert!(run(diagonal.clone()).is_ok());
        diagonal[(1, 1)] = Q::ONE / &huge;
        assert!(run(diagonal).is_ok());
        assert!(!matches!(
            a.exact_minimize(&h, &[huge, Q::ONE], &b, 2, 1),
            Err(QpError::Limit)
        ));
        // Strict diagonal dominance gives SPD, with large denominators
        // accumulating well past 8192 bits in LDLᵀ.
        let h = Array2::from_shape_fn((6, 6), |(i, j)| {
            if i == j {
                Q::ONE
            } else {
                Q::ONE / (&large + q((6 * i.max(j) + i.min(j)) as i128))
            }
        });
        let a = Array2::from_elem((0, 6), Q::ZERO);
        let solved = a.exact_minimize(&h, &vec![Q::ZERO; 6], &[], 0, 1).unwrap();
        assert!(matches!(solved.certificate, QpCertificate::Optimal { .. }));
    }

    // In two dimensions the minimum occurs at a stationary point,
    // a stationary point along one line, or a vertex. Sample each
    // line at three equally spaced points to fit its exact parabola.
    fn geometric_minimum(a: &Array2<Q>, h: &Array2<Q>, c: &[Q], b: &[Q]) -> Option<Q> {
        let mut lines: Vec<_> = b
            .iter()
            .enumerate()
            .map(|(i, z)| (a[(i, 0)].clone(), a[(i, 1)].clone(), z.clone()))
            .collect();
        lines.push((-Q::ONE, Q::ZERO, Q::ZERO));
        lines.push((Q::ZERO, -Q::ONE, Q::ZERO));
        let (l, d, r) = (&h[(0, 0)], &h[(0, 1)], &h[(1, 1)]);
        let cost =
            |x: &Q, y: &Q| (l * x * x + r * y * y) / q(2) + d * x * y + &c[0] * x + &c[1] * y;
        let mut best: Option<Q> = None;
        let mut visit = |x: Q, y: Q| {
            if lines.iter().all(|(u, v, w)| u * &x + v * &y <= *w) {
                let value = cost(&x, &y);
                if best.as_ref().is_none_or(|old| &value < old) {
                    best = Some(value);
                }
            }
        };
        let det = l * r - d * d;
        visit(
            (d * &c[1] - r * &c[0]) / &det,
            (d * &c[0] - l * &c[1]) / &det,
        );
        for (i, (u, v, w)) in lines.iter().enumerate() {
            let (x, y) = if *u != Q::ZERO {
                (w / u, Q::ZERO)
            } else if *v != Q::ZERO {
                (Q::ZERO, w / v)
            } else {
                continue;
            };
            let left = cost(&(&x - v), &(&y + u));
            let right = cost(&(&x + v), &(&y - u));
            let t = (&left - &right) / (q(2) * (left + right - q(2) * cost(&x, &y)));
            visit(x + v * &t, y - u * &t);
            for (p, r, s) in &lines[..i] {
                let det = u * r - v * p;
                if det != Q::ZERO {
                    visit((w * r - v * s) / &det, (u * s - w * p) / &det);
                }
            }
        }
        best
    }

    #[test]
    fn geometric_minimum_grid() {
        for off in [-2, 0, 2] {
            let h = arr2(&[[3, off], [off, 2]]).mapv(q);
            for u in -1..=1 {
                for v in -1..=1 {
                    let a = arr2(&[[1, 0], [0, 1], [u, v], [-1, 1]]).mapv(q);
                    for w in -2..=2 {
                        let b = [q(2), q(3), Q::new(w, 2).unwrap(), Q::ZERO];
                        for c in [[-7, -2], [1, -2], [2, 1]] {
                            let c = c.map(q);
                            let expected = geometric_minimum(&a, &h, &c, &b);
                            let computed = match verify(&a, &h, &c, &b).certificate {
                                QpCertificate::Optimal { objective, .. } => Some(objective),
                                QpCertificate::Infeasible { .. } => None,
                            };
                            assert_eq!(computed, expected);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn ndarray_strides() {
        let padded = arr2(&[[4, 0, 1], [0, 0, 0], [1, 0, 2]]).mapv(q);
        let h = padded.slice(s![..;2,..;2]);
        let a = arr2(&[[1, 0, 1]]).mapv(q);
        let a = a.slice(s![..,..;2]);
        let result = verify(&a, &h, &[-4, -3].map(q), &[Q::ONE]);
        assert_eq!(result.active_sets, 2);
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2, RowVector2};

    use super::{Q, QpCertificate, q, verify};

    #[test]
    fn static_dynamic_and_mixed_views() {
        let h = Matrix2::from_row_slice(&[4, 1, 1, 2].map(q));
        let a = RowVector2::from_row_slice(&[Q::ONE, Q::ONE]);
        let c = [-4, -3].map(q);
        let r = verify(&a, &h, &c, &[Q::ONE]);
        let hd = DMatrix::from_row_slice(3, 2, &[0, 0, 4, 1, 1, 2].map(q));
        let view = hd.view((1, 0), (2, 2));
        assert_eq!(verify(&a, &view, &c, &[Q::ONE]), r);
        let QpCertificate::Optimal { solution, .. } = r.certificate else {
            panic!()
        };
        let half = Q::new(1, 2).unwrap();
        assert_eq!(solution, [half.clone(), half]);
        let infeasible = DMatrix::from_element(1, 0, Q::ZERO);
        let h = DMatrix::from_element(0, 0, Q::ZERO);
        assert!(matches!(
            verify(&infeasible, &h, &[], &[-Q::ONE]).certificate,
            QpCertificate::Infeasible { .. }
        ));
    }
}
