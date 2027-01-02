//! Exact adjugate witnesses for independently varying matrix entries.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    ComponentInverseVerification as Component, Verification, VerifiedComponentInverse,
    VerifiedInverse,
};

type Bounds = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(n: i128) -> Bounds {
    Bounds::singleton(D::from(n)).unwrap()
}

// Row-major entries in hundredths. The first midpoint pivot vanishes.
const MID: [i128; 9] = [0, 200, -100, 100, 300, 100, 300, 0, 400];
const RAD: [i128; 9] = [1, 2, 1, 2, 2, 2, 1, 2, 1];

fn entry(i: usize, j: usize) -> Bounds {
    let k = 3 * i + j;
    Bounds::new(D::new(MID[k] - RAD[k], 2), D::new(MID[k] + RAD[k], 2)).unwrap()
}

// Use the adjugate formula, independently of midpoint elimination.
fn inverse([a, b, c, d, e, f, g, h, i]: [i128; 9]) -> [Q; 9] {
    let adj = [
        e * i - f * h,
        c * h - b * i,
        b * f - c * e,
        f * g - d * i,
        a * i - c * g,
        c * d - a * f,
        d * h - e * g,
        b * g - a * h,
        a * e - b * d,
    ];
    let det = a * adj[0] + b * adj[3] + c * adj[6];
    adj.map(|m| Q::new(100 * m * det.signum(), det.unsigned_abs()).unwrap())
}

fn corners<V: Index<(usize, usize), Output = Bounds>>(
    matrix: &(impl VerifiedInverse<Output = V> + VerifiedComponentInverse<Output = V>),
) -> Test {
    let centers = inverse(MID);
    for p in [1, 9, 48] {
        let Verification::Certified {
            bounds,
            defect,
            radius,
        } = matrix.verified_inverse(p)?
        else {
            panic!("expected an invertible family");
        };
        assert_eq!(defect, Q::new(29, 175)?);
        assert_eq!(radius, Q::new(743, 4088)?);
        let Component::Certified {
            bounds: tight,
            columns,
        } = matrix.verified_component_inverse(p)?
        else {
            panic!("expected componentwise inclusion");
        };
        assert_eq!(columns.len(), 3);
        let mut entries = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                assert_eq!(columns[j].center[i], centers[3 * i + j]);
                assert!(bounds[(i, j)].encloses(tight[(i, j)].clone()));
                let (lo, hi) = bounds[(i, j)].as_bounds();
                let (a, b) = tight[(i, j)].as_bounds();
                entries.push((
                    lo.to_rational()?,
                    hi.to_rational()?,
                    a.to_rational()?,
                    b.to_rational()?,
                ));
            }
        }
        for mask in 0..512 {
            let corner = core::array::from_fn(|k| {
                MID[k]
                    + if mask & (1 << k) == 0 {
                        -RAD[k]
                    } else {
                        RAD[k]
                    }
            });
            for (k, value) in inverse(corner).into_iter().enumerate() {
                let (lo, hi, a, b) = &entries[k];
                assert!(lo <= &value && &value <= hi, "p={p}, corner={mask}, k={k}");
                assert!(&centers[k] - &radius <= value && value <= &centers[k] + &radius);
                assert!(a <= &value && &value <= b);
                let r = &columns[k % 3].radii[k / 3];
                assert!(&centers[k] - r <= value && value <= &centers[k] + r);
            }
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr2, s};
    use numkit_arrays::{
        ComponentVerification, SolveError, VerificationError, VerifiedComponentSolve, VerifiedSolve,
    };

    use super::{
        Bounds, Component, D, Q, Test, Verification, VerifiedComponentInverse, VerifiedInverse,
        corners, entry, point,
    };

    #[test]
    fn reversed_transpose_and_individual_columns() -> Test {
        let stored = Array2::from_shape_fn((3, 3), |(i, j)| entry(2 - j, i));
        let view = stored.slice(s![.., ..;-1]).reversed_axes();
        corners(&view)?;
        let Verification::Certified { bounds, defect, .. } = view.verified_inverse(16)? else {
            panic!("expected contraction");
        };
        assert!(bounds.t().is_standard_layout());
        let Component::Certified {
            bounds: tight,
            columns,
        } = view.verified_component_inverse(16)?
        else {
            panic!("expected componentwise inclusion");
        };
        assert!(tight.t().is_standard_layout());
        for (j, numerator) in [743, 612, 281].into_iter().enumerate() {
            let e = Array1::from_shape_fn(3, |i| point(i128::from(i == j)));
            let expected = Verification::Certified {
                bounds: bounds.column(j).to_owned(),
                defect: defect.clone(),
                radius: Q::new(numerator, 4088)?,
            };
            assert_eq!(view.verified_solve(&e, 16)?, expected);
            assert_eq!(
                view.verified_component_solve(&e, 16)?,
                ComponentVerification::Certified {
                    bounds: tight.column(j).to_owned(),
                    certificate: columns[j].clone(),
                }
            );
        }
        Ok(())
    }

    #[test]
    fn singular_undecided_and_strict_contraction() -> Test {
        let singular = arr2(&[[1, 2], [2, 4]]).mapv(point);
        assert_eq!(
            singular.verified_inverse(4)?,
            Verification::SingularMidpoint { column: 1 }
        );
        let crossing = Bounds::new(-D::ONE, D::ONE)?;
        let family = arr2(&[[point(1), crossing], [point(0), point(1)]]);
        // The determinant is identically one, yet the sufficient test fails.
        assert_eq!(
            family.verified_inverse(4)?,
            Verification::Unresolved { defect: Q::ONE }
        );
        for high in [2, 3] {
            let a = arr2(&[[Bounds::new(D::from(2 - high), D::from(high))?]]);
            assert_eq!(
                a.verified_inverse(4)?,
                Verification::Unresolved {
                    defect: Q::from_integer(high - 1)
                }
            );
        }
        let eps = D::new(1, 50);
        let a = arr2(&[[Bounds::new(eps.clone(), D::from(2) - &eps)?]]);
        let Verification::Certified {
            bounds,
            defect,
            radius,
        } = a.verified_inverse(1)?
        else {
            panic!("strict inequality must survive one-digit output");
        };
        assert_eq!(defect, Q::ONE - eps.to_rational()?);
        assert_eq!(radius, D::new(1, -50).to_rational()? - Q::ONE);
        assert_eq!(bounds[(0, 0)].as_bounds().1, &D::new(1, -50));
        Ok(())
    }

    #[test]
    fn shapes_and_preflight() -> Test {
        let empty = Array2::from_elem((0, 0), point(0));
        assert_eq!(
            empty.verified_inverse(4096)?,
            Verification::Certified {
                bounds: empty.clone(),
                defect: Q::ZERO,
                radius: Q::ZERO,
            }
        );
        let a = arr2(&[[point(1)]]);
        assert_eq!(
            a.broadcast((2, 3)).unwrap().verified_inverse(0),
            Err(VerificationError::System(SolveError::NonSquare {
                rows: 2,
                columns: 3
            }))
        );
        assert!(a.broadcast((33, 33)).unwrap().verified_inverse(1).is_ok());
        for p in [0, usize::MAX] {
            assert_eq!(a.verified_inverse(p), Err(VerificationError::Limit));
        }
        assert!(a.verified_inverse(4097).is_ok());
        for t in [
            D::new(1, -1024),
            D::new(1, 1025),
            D::new(1, -1023) + D::new(1, 1),
        ] {
            assert!(matches!(
                arr2(&[[Bounds::singleton(t)?]]).verified_inverse(32)?,
                Verification::Certified { .. }
            ));
        }
        let max_exp = D::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?;
        assert!(matches!(
            arr2(&[[Bounds::singleton(max_exp)?]]).verified_inverse(32),
            Err(VerificationError::Arithmetic(_))
        ));
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2};
    use numkit_arrays::{SolveError, VerificationError};

    use super::{Bounds, D, Q, Test, Verification, VerifiedInverse, corners, entry, point};

    #[test]
    fn stepped_inverse() -> Test {
        let matrix = DMatrix::from_fn(5, 5, |i, j| {
            if i % 2 == 0 && j % 2 == 0 {
                entry(i / 2, j / 2)
            } else {
                point(99)
            }
        });
        corners(&matrix.view_with_steps((0, 0), (3, 3), (1, 1)))
    }

    #[test]
    fn zero_and_nonzero_column_radii() -> Test {
        let a = Matrix2::new(
            Bounds::new(D::from(3), D::from(5))?,
            point(0),
            point(0),
            point(-3),
        );
        let expected = DMatrix::from_row_slice(
            2,
            2,
            &[
                Bounds::new(D::new(1666, 4), D::new(3334, 4))?,
                point(0),
                point(0),
                Bounds::new(D::new(-3334, 4), D::new(-3333, 4))?,
            ],
        );
        assert_eq!(
            a.verified_inverse(4)?,
            Verification::Certified {
                bounds: expected,
                defect: Q::new(1, 4)?,
                radius: Q::new(1, 12)?,
            }
        );
        Ok(())
    }

    #[test]
    fn tiny_exact_pivot_and_extreme_zero() -> Test {
        let tiny = Bounds::singleton(D::new(1, 1024))?;
        let zero = Bounds::singleton(D::new(0, i32::MAX))?;
        let a = Matrix2::new(tiny.clone(), point(1), tiny, zero);
        let expected = DMatrix::from_row_slice(
            2,
            2,
            &[
                point(0),
                Bounds::singleton(D::new(1, -1024))?,
                point(1),
                point(-1),
            ],
        );
        assert_eq!(
            a.verified_inverse(1)?,
            Verification::Certified {
                bounds: expected,
                defect: Q::ZERO,
                radius: Q::ZERO,
            }
        );
        Ok(())
    }

    #[test]
    fn empty_and_rectangular() -> Test {
        let empty = DMatrix::from_element(0, 0, point(0));
        assert_eq!(
            empty.verified_inverse(16)?,
            Verification::Certified {
                bounds: empty.clone(),
                defect: Q::ZERO,
                radius: Q::ZERO,
            }
        );
        assert_eq!(
            DMatrix::from_element(0, 1, point(0)).verified_inverse(16),
            Err(VerificationError::System(SolveError::NonSquare {
                rows: 0,
                columns: 1
            }))
        );
        Ok(())
    }
}
