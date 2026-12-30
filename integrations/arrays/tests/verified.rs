//! Containment checks with an independent exact two-equation solver.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{Verification, VerifiedSolve};

type Bounds = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(value: i128) -> Bounds {
    Bounds::singleton(D::from(value)).unwrap()
}

// Entries a00, a01, a10, a11, b0 and b1 in hundredths.
const LO: [i128; 6] = [-1, 198, 297, 99, 98, -203];
const HI: [i128; 6] = [1, 202, 303, 101, 102, -197];

fn system() -> [Bounds; 6] {
    core::array::from_fn(|k| Bounds::new(D::new(LO[k], 2), D::new(HI[k], 2)).unwrap())
}

fn check_corners(result: Verification<impl Index<usize, Output = Bounds>>) -> Test {
    let Verification::Certified {
        bounds,
        defect,
        radius,
    } = result
    else {
        panic!("expected uniform contraction");
    };
    assert_eq!(defect, Q::new(11, 600)?);
    assert_eq!(radius, Q::new(95, 3534)?);
    for bits in 0..64 {
        let [a, b, c, d, e, f] =
            core::array::from_fn(|k| if bits & (1 << k) == 0 { LO[k] } else { HI[k] });
        // Cramer's rule. The common scale of all six inputs cancels.
        let det = a * d - b * c;
        for (i, num) in [e * d - b * f, a * f - e * c].into_iter().enumerate() {
            let exact = Q::new(num * det.signum(), det.unsigned_abs())?;
            let (lo, hi) = bounds[i].as_bounds();
            assert!(
                lo.to_rational()? <= exact && exact <= hi.to_rational()?,
                "corner {bits}, coordinate {i}"
            );
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};
    use numkit_arrays::{SolveError, VerificationError};

    use super::{Bounds, D, Q, Test, Verification, VerifiedSolve, check_corners, point, system};

    #[test]
    fn transposed_and_reversed() -> Test {
        let [a, b, c, d, e, f] = system();
        let data = arr2(&[[a, c], [b, d]]);
        let rhs = arr1(&[f, e]);
        for precision in [1, 8, 40] {
            check_corners(data.t().verified_solve(&rhs.slice(s![..;-1]), precision)?)?;
        }
        Ok(())
    }

    #[test]
    fn multiple_swaps_and_exact_rhs_uncertainty() -> Test {
        let a = arr2(&[[0, 0, 2], [3, 0, 1], [0, 4, 1]]).mapv(point);
        let rhs = arr1(&[Bounds::new(D::from(-2), D::from(2))?, point(0), point(4)]);
        let expected = arr1(&[
            Bounds::new(D::new(-334, 3), D::new(334, 3))?,
            Bounds::new(D::new(75, 2), D::new(125, 2))?,
            Bounds::new(D::from(-1), D::from(1))?,
        ]);
        assert_eq!(
            a.verified_solve(&rhs, 3)?,
            Verification::Certified {
                bounds: expected,
                defect: Q::ZERO,
                radius: Q::ONE
            }
        );
        Ok(())
    }

    #[test]
    fn singular_and_undecided_families() -> Test {
        let uncertain = Bounds::new(D::from(-1), D::from(1))?;
        let v = arr1(&[point(1)]);
        assert_eq!(
            arr2(&[[uncertain.clone()]]).verified_solve(&v, 4)?,
            Verification::SingularMidpoint { column: 0 }
        );
        assert_eq!(
            arr2(&[[Bounds::new(D::ZERO, D::from(2))?]]).verified_solve(&v, 4)?,
            Verification::Unresolved { defect: Q::ONE }
        );
        let rhs = arr1(&[point(1), point(2)]);
        let singular = arr2(&[[1, 2], [2, 4]]).mapv(point);
        assert_eq!(
            singular.verified_solve(&rhs, 4)?,
            Verification::SingularMidpoint { column: 1 }
        );
        // Every matrix in this family has determinant one. The sufficient test still fails.
        let a = arr2(&[[point(1), uncertain], [point(0), point(1)]]);
        assert_eq!(
            a.verified_solve(&rhs, 4)?,
            Verification::Unresolved { defect: Q::ONE }
        );
        Ok(())
    }

    #[test]
    fn strict_test_at_low_output_precision() -> Test {
        let eps = D::new(1, 40);
        let a = arr2(&[[Bounds::new(eps.clone(), D::from(2) - &eps)?]]);
        let Verification::Certified {
            bounds,
            defect,
            radius,
        } = a.verified_solve(&arr1(&[point(1)]), 1)?
        else {
            panic!("defect strictly below one");
        };
        assert_eq!(defect, Q::ONE - eps.to_rational()?);
        assert_eq!(radius, D::new(1, -40).to_rational()? - Q::ONE);
        assert_eq!(bounds[0].as_bounds().1, &D::new(1, -40));
        Ok(())
    }

    #[test]
    fn shapes_and_limits() -> Test {
        let empty = Array2::from_elem((0, 0), point(0));
        let b = Array1::from_elem(0, point(0));
        assert_eq!(
            empty.verified_solve(&b, 4096)?,
            Verification::Certified {
                bounds: b.clone(),
                defect: Q::ZERO,
                radius: Q::ZERO
            }
        );
        let rect = Array2::from_elem((0, 1), point(0));
        assert_eq!(
            rect.verified_solve(&b, 0),
            Err(VerificationError::System(SolveError::NonSquare {
                rows: 0,
                columns: 1
            }))
        );
        let a = arr2(&[[point(1)]]);
        assert_eq!(
            a.verified_solve(&b, 1),
            Err(VerificationError::System(SolveError::Length {
                expected: 1,
                actual: 0
            }))
        );
        let b = arr1(&[point(1)]);
        assert!(
            a.broadcast((33, 33))
                .unwrap()
                .verified_solve(&b.broadcast(33).unwrap(), 1)
                .is_ok()
        );
        assert_eq!(a.verified_solve(&b, 0), Err(VerificationError::Limit));
        assert!(a.verified_solve(&b, 4097).is_ok());
        for exponent in [-1024, 1025] {
            let wide = Bounds::singleton(D::new(1, exponent))?;
            assert!(matches!(
                a.verified_solve(&arr1(&[wide]), 20)?,
                Verification::Certified { .. }
            ));
        }
        let max_exp = Bounds::singleton(D::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?)?;
        assert!(matches!(
            a.verified_solve(&arr1(&[max_exp]), 20),
            Err(VerificationError::Arithmetic(_))
        ));
        let many_digits = Bounds::singleton(D::new(1, -1023) + D::new(1, 1))?;
        assert!(matches!(
            a.verified_solve(&arr1(&[many_digits]), 20)?,
            Verification::Certified { .. }
        ));
        let zero = Bounds::singleton(D::new(0, i32::MAX))?;
        assert!(matches!(
            a.verified_solve(&arr1(&[zero]), 20)?,
            Verification::Certified { .. }
        ));
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix2, Vector2};

    use super::{Bounds, D, Q, Test, Verification, VerifiedSolve, check_corners, point, system};

    #[test]
    fn stepped_matrix_and_vector() -> Test {
        let [a, b, c, d, e, f] = system();
        let m = DMatrix::from_row_slice(
            3,
            3,
            &[a, point(9), b, point(9), point(9), point(9), c, point(9), d],
        );
        let values = DVector::from_vec(vec![e, point(9), f]);
        let matrix = m.view_with_steps((0, 0), (2, 2), (1, 1));
        let rhs = values.rows_with_step(0, 2, 1);
        for precision in [1, 8, 40] {
            check_corners(matrix.verified_solve(&rhs, precision)?)?;
        }
        Ok(())
    }

    #[test]
    fn near_singular_and_tiny_pivot() -> Test {
        let eps = D::new(1, 400);
        let tiny = Bounds::singleton(eps.clone())?;
        let near = Matrix2::new(
            point(1),
            point(1),
            point(1),
            Bounds::singleton(D::ONE + &eps)?,
        );
        let weak = Matrix2::new(tiny.clone(), point(1), point(1), point(1));
        for (matrix, rhs, x0) in [
            (near, Vector2::new(point(0), tiny), -1),
            (weak, Vector2::new(point(1), point(1)), 0),
        ] {
            let expected = DVector::from_vec(vec![point(x0), point(1)]);
            assert_eq!(
                matrix.verified_solve(&rhs, 2)?,
                Verification::Certified {
                    bounds: expected,
                    defect: Q::ZERO,
                    radius: Q::ZERO
                }
            );
        }
        Ok(())
    }

    #[test]
    fn outward_rounding_in_both_directions() -> Test {
        let m = Matrix2::new(point(3), point(0), point(0), point(-3));
        let b = Vector2::new(point(1), point(1));
        let expected = DVector::from_vec(vec![
            Bounds::new(D::new(333, 3), D::new(334, 3))?,
            Bounds::new(D::new(-334, 3), D::new(-333, 3))?,
        ]);
        assert_eq!(
            m.verified_solve(&b, 3)?,
            Verification::Certified {
                bounds: expected,
                defect: Q::ZERO,
                radius: Q::ZERO
            }
        );
        Ok(())
    }

    #[test]
    fn component_bound_preserves_unaffected_solution() -> Test {
        let m = Matrix2::new(
            Bounds::new(D::from(3), D::from(5))?,
            point(0),
            point(0),
            point(2),
        );
        let b = Vector2::new(point(1), point(-4));
        let Verification::Certified { bounds, .. } = m.verified_solve(&b, 4)? else {
            panic!("expected contraction")
        };
        assert_eq!(bounds[0], Bounds::new(D::new(1666, 4), D::new(3334, 4))?);
        assert_eq!(bounds[1], point(-2));
        Ok(())
    }
}
