//! Strict inclusion and exact solutions independent of the comparison solve.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    ComponentVerification as Component, Verification, VerifiedComponentSolve, VerifiedSolve,
};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: i128) -> I {
    I::singleton(D::from(x)).unwrap()
}

#[cfg(feature = "ndarray")]
fn span(a: i128, b: i128) -> I {
    I::new(D::from(a), D::from(b)).unwrap()
}

// Row-major matrix, then right-hand side in tenths.
const MID: [i128; 6] = [40, -20, 10, 30, 1, 123];

fn family() -> [I; 6] {
    MID.map(|x| I::new(D::new(x - 1, 1), D::new(x + 1, 1)).unwrap())
}

fn grid<V: Index<usize, Output = I>>(result: Component<V>, uniform: Verification<V>) -> Test {
    let Component::Certified {
        bounds,
        certificate,
    } = result
    else {
        panic!("strict inclusion failed");
    };
    let Verification::Certified { bounds: old, .. } = uniform else {
        panic!("uniform contraction failed");
    };
    for i in 0..2 {
        assert!(old[i].encloses(bounds[i].clone()));
        assert!(certificate.test_radii[i] > certificate.image_radii[i]);
        assert!(certificate.image_radii[i] >= certificate.radii[i]);
    }
    // Every lower endpoint, midpoint and upper endpoint choice, 3⁶
    // systems in total. Solve over the integers by Cramer's rule.
    for mut code in 0..729 {
        let [a, b, c, d, e, f] = MID.map(|v| {
            let offset = code % 3 - 1;
            code /= 3;
            v + offset
        });
        let det = a * d - b * c;
        assert!(det > 0);
        for (i, num) in [e * d - b * f, a * f - e * c].into_iter().enumerate() {
            let witness = Q::new(num, det.unsigned_abs())?;
            let (lo, hi) = bounds[i].as_bounds();
            assert!(lo.to_rational()? <= witness && witness <= hi.to_rational()?);
            let (y, r) = (&certificate.center[i], &certificate.radii[i]);
            assert!(y - r <= witness && witness <= y + r);
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr1, arr2, s};
    use numkit_arrays::{SolveError, VerificationError};

    use super::{
        Component, D, I, Q, Test, Verification, VerifiedComponentSolve, VerifiedSolve, family,
        grid, point, span,
    };

    #[test]
    fn exact_grid_and_reversed_views() -> Test {
        let [a, b, c, d, e, f] = family();
        let data = arr2(&[[a, c], [b, d]]);
        let a = data.t();
        let rhs = arr1(&[f, e]);
        let b = rhs.slice(s![..;-1]);
        for p in [1, 9, 30] {
            grid(a.verified_component_solve(&b, p)?, a.verified_solve(&b, p)?)?;
        }
        Ok(())
    }

    #[test]
    fn strict_inclusion_when_uniform_test_fails() -> Test {
        // B = [[0,2],[1/8,0]], so ‖B‖∞ = 2 but B² = I/4.
        let eighth = I::new(D::new(-125, 3), D::new(125, 3))?;
        let a = arr2(&[[point(1), span(-2, 2)], [eighth, point(1)]]);
        let b = arr1(&[point(1), point(2)]);
        assert_eq!(
            a.verified_solve(&b, 8)?,
            Verification::Unresolved {
                defect: Q::from_integer(2)
            }
        );
        let Component::Certified {
            bounds,
            certificate: c,
        } = a.verified_component_solve(&b, 8)?
        else {
            panic!("strict inclusion failed");
        };
        assert_eq!(c.center, [Q::ONE, Q::from_integer(2)]);
        assert_eq!(c.radii, [Q::new(17, 3)?, Q::new(5, 6)?]);
        assert_eq!(c.test_radii, [Q::new(29, 3)?, Q::new(7, 3)?]);
        assert_eq!(c.image_radii, [Q::new(26, 3)?, Q::new(4, 3)?]);
        assert_eq!(
            c.image_radii[0],
            Q::from_integer(4) + Q::from_integer(2) * &c.test_radii[1]
        );
        assert_eq!(
            c.image_radii[1],
            Q::new(1, 8)? * (Q::ONE + &c.test_radii[0])
        );
        // Both upper bounds are attained for the two negative endpoints.
        for (i, x) in [Q::new(20, 3)?, Q::new(17, 6)?].iter().enumerate() {
            let (lo, hi) = bounds[i].as_bounds();
            assert!(&lo.to_rational()? <= x && x <= &hi.to_rational()?);
        }
        Ok(())
    }

    #[test]
    fn failed_inclusion_even_with_zero_residual() -> Test {
        // Singular comparison matrix at 1 and negative test radius at 2.
        for x in [span(0, 2), span(-1, 3)] {
            assert_eq!(
                arr2(&[[x]]).verified_component_solve(&arr1(&[point(0)]), 4)?,
                Component::Unresolved
            );
        }
        let singular = arr2(&[[point(1), point(2)], [point(2), point(4)]]);
        assert_eq!(
            singular.verified_component_solve(&arr1(&[point(0), point(0)]), 4)?,
            Component::SingularMidpoint { column: 1 }
        );
        Ok(())
    }

    #[test]
    fn dimensions_precision_and_endpoints() -> Test {
        let b = arr1(&[point(0)]);
        let a = Array2::from_elem((2, 1), point(1));
        assert_eq!(
            a.verified_component_solve(&b, 0),
            Err(VerificationError::System(SolveError::NonSquare {
                rows: 2,
                columns: 1
            }))
        );
        let square = Array2::from_elem((2, 2), point(1));
        assert_eq!(
            square.verified_component_solve(&b, 2),
            Err(VerificationError::System(SolveError::Length {
                expected: 2,
                actual: 1
            }))
        );
        let a0 = Array2::from_elem((0, 0), point(1));
        assert_eq!(
            a0.verified_component_solve(&b.broadcast(0).unwrap(), 0),
            Err(VerificationError::Limit)
        );
        for (n, p) in [(33, 2), (1, 4097)] {
            let a = Array2::from_elem((n, n), point(1));
            assert!(
                a.verified_component_solve(&b.broadcast(n).unwrap(), p)
                    .is_ok()
            );
        }
        let huge = I::singleton(D::new(1, 1025))?;
        assert!(arr2(&[[huge]]).verified_component_solve(&b, 2).is_ok());
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix2, Vector2};

    use super::{
        Component, D, I, Q, Test, Verification, VerifiedComponentSolve, VerifiedSolve, family,
        grid, point,
    };

    #[test]
    fn fixed_matrix_and_stepped_rhs() -> Test {
        let [a, b, c, d, e, f] = family();
        let a = Matrix2::new(a, b, c, d);
        let data = DVector::from_vec(vec![e, point(99), f]);
        let b = data.rows_with_step(0, 2, 1);
        grid(
            a.verified_component_solve(&b, 18)?,
            a.verified_solve(&b, 18)?,
        )
    }

    #[test]
    fn badly_scaled_coordinates() -> Test {
        let d = I::new(D::new(9, 1), D::new(11, 1))?;
        let a = Matrix2::new(d.clone(), point(0), point(0), d);
        let b = Vector2::new(point(1_000_000_000), I::singleton(D::new(1, 9))?);
        let Verification::Certified { bounds: old, .. } = a.verified_solve(&b, 16)? else {
            panic!()
        };
        let Component::Certified {
            bounds,
            certificate: c,
        } = a.verified_component_solve(&b, 16)?
        else {
            panic!()
        };
        assert!(old[1].contains_zero());
        assert!(!bounds[1].contains_zero());
        assert!(old[1].encloses(bounds[1].clone()));
        assert_eq!(
            c.radii,
            [Q::new(1_000_000_000, 9)?, Q::new(1, 9_000_000_000)?]
        );
        Ok(())
    }

    #[test]
    fn empty_and_point_matrix() -> Test {
        for n in [0, 2, 32] {
            let a = DMatrix::from_fn(n, n, |i, j| point(if i == j { 3 } else { 0 }));
            let b = DVector::from_element(n, point(1));
            let Component::Certified {
                bounds,
                certificate: c,
            } = a.verified_component_solve(&b, 4)?
            else {
                panic!()
            };
            assert_eq!(c.radii, vec![Q::ZERO; n]);
            assert_eq!(c.image_radii, vec![Q::ZERO; n]);
            assert_eq!(c.test_radii, vec![Q::ONE; n]);
            for value in &bounds {
                assert_eq!(value, &I::new(D::new(3333, 4), D::new(3334, 4))?);
            }
        }
        Ok(())
    }
}
