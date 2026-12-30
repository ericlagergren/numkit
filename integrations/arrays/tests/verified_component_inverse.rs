//! Exact comparison equations, scaled inverse columns and failure semantics.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    ComponentCertificate, ComponentInverseVerification as Inverse, ComponentVerification,
    VerifiedComplexComponentInverse, VerifiedComponentInverse,
};

type Axis = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(n: i128) -> Axis {
    Axis::singleton(D::from(n)).unwrap()
}

fn pair(re: i128, im: i128) -> Complex<Axis> {
    Complex::new(point(re), point(im))
}

// For an identity right-hand side z = B |y|, so the error map is
// B (|y| + X). Verify the exact image and fixed point independently.
fn proof(c: &ComponentCertificate, b: impl Fn(&[Q]) -> Vec<Q>) {
    let image = |x: &[Q]| {
        let v: Vec<_> = c
            .center
            .iter()
            .zip(x)
            .map(|(a, r)| if a.is_sign_negative() { r - a } else { r + a })
            .collect();
        b(&v)
    };
    assert_eq!(image(&c.test_radii), c.image_radii);
    assert_eq!(image(&c.radii), c.radii);
    for (x, h) in c.test_radii.iter().zip(&c.image_radii) {
        assert!(x > h && h >= &Q::ZERO);
    }
}

#[cfg(feature = "ndarray")]
#[test]
fn scaled_real_columns() -> Test {
    use ndarray::arr2;
    use numkit_arrays::{Verification, VerifiedComponentSolve, VerifiedInverse};

    let u = Axis::new(D::from(-2), D::from(2))?;
    let v = Axis::new(D::new(-125, 3), D::new(125, 3))?;
    let a = arr2(&[[point(1), u], [v, point(1)]]);
    let identity = arr2(&[[point(1), point(0)], [point(0), point(1)]]);
    assert!(matches!(
        a.verified_inverse(12)?,
        Verification::Unresolved { .. }
    ));
    let Inverse::Certified { bounds, columns } = a.verified_component_inverse(12)? else {
        panic!("scaled real inverse was not certified");
    };
    let two = Q::from_integer(2);
    let eighth = Q::new(1, 8)?;
    assert_eq!(columns[0].radii, [Q::new(1, 3)?, Q::new(1, 6)?]);
    assert_eq!(columns[1].radii, [Q::new(8, 3)?, Q::new(1, 3)?]);
    for (j, c) in columns.into_iter().enumerate() {
        proof(&c, |v| vec![&two * &v[1], &eighth * &v[0]]);
        assert_eq!(
            a.verified_component_solve(&identity.column(j), 12)?,
            ComponentVerification::Certified {
                bounds: bounds.column(j).to_owned(),
                certificate: c
            }
        );
    }
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn scaled_complex_columns() -> Test {
    use nalgebra::Matrix2;
    use numkit_arrays::{Verification, VerifiedComplexComponentSolve, VerifiedComplexInverse};

    let u = Axis::new(D::from(-2), D::from(2))?;
    let v = Axis::new(D::new(-125, 3), D::new(125, 3))?;
    let a = Matrix2::new(
        pair(0, 1),
        Complex::new(u, point(0)),
        Complex::new(point(0), v),
        pair(1, 0),
    );
    let identity = Matrix2::new(pair(1, 0), pair(0, 0), pair(0, 0), pair(1, 0));
    assert!(matches!(
        a.verified_complex_inverse(12)?,
        Verification::Unresolved { .. }
    ));
    let Inverse::Certified { bounds, columns } = a.verified_complex_component_inverse(12)? else {
        panic!("scaled complex inverse was not certified");
    };
    let two = Q::from_integer(2);
    let eighth = Q::new(1, 8)?;
    assert_eq!(columns[0].center, [Q::ZERO, -Q::ONE, Q::ZERO, Q::ZERO]);
    assert_eq!(
        columns[0].radii,
        [Q::ZERO, Q::new(1, 3)?, Q::new(1, 6)?, Q::ZERO]
    );
    assert_eq!(
        columns[1].radii,
        [Q::ZERO, Q::new(8, 3)?, Q::new(1, 3)?, Q::ZERO]
    );
    for (j, c) in columns.into_iter().enumerate() {
        proof(&c, |v| {
            vec![&two * &v[3], &two * &v[2], &eighth * &v[1], &eighth * &v[0]]
        });
        assert_eq!(
            a.verified_complex_component_solve(&identity.column(j), 12)?,
            ComponentVerification::Certified {
                bounds: bounds.column(j).into_owned(),
                certificate: c
            }
        );
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn zero_residual_still_requires_strict_inclusion() -> Test {
    use ndarray::{arr1, arr2};
    use numkit_arrays::{VerifiedComplexComponentSolve, VerifiedComponentSolve};

    // The first column has z = 0. For the second diagonal entry
    // I − B is singular at radius 1 and has negative inverse at 2.
    for radius in [1, 2] {
        let d = Axis::new(D::from(1 - radius), D::from(1 + radius))?;
        let a = arr2(&[[point(1), point(0)], [point(0), d.clone()]]);
        let e = arr1(&[point(1), point(0)]);
        assert_eq!(
            a.verified_component_solve(&e, 8)?,
            ComponentVerification::Unresolved
        );
        assert_eq!(a.verified_component_inverse(8)?, Inverse::Unresolved);

        let z = arr2(&[
            [pair(1, 0), pair(0, 0)],
            [pair(0, 0), Complex::new(point(0), d)],
        ]);
        let e = arr1(&[pair(1, 0), pair(0, 0)]);
        assert_eq!(
            z.verified_complex_component_solve(&e, 8)?,
            ComponentVerification::Unresolved
        );
        assert_eq!(
            z.verified_complex_component_inverse(8)?,
            Inverse::Unresolved
        );
    }
    let a = arr2(&[[1, 2], [2, 4]]).mapv(point);
    let z = arr2(&[[pair(0, 1), pair(1, 1)], [pair(-1, 0), pair(-1, 1)]]);
    assert_eq!(
        a.verified_component_inverse(8)?,
        Inverse::SingularMidpoint { column: 1 }
    );
    assert_eq!(
        z.verified_complex_component_inverse(8)?,
        Inverse::SingularMidpoint { column: 1 }
    );
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn empty_and_limits() -> Test {
    use nalgebra::DMatrix;
    use numkit_arrays::{SolveError, VerificationError};

    let a = DMatrix::from_element(0, 0, point(0));
    let z = DMatrix::from_element(0, 0, pair(0, 0));
    assert_eq!(
        a.verified_component_inverse(4096)?,
        Inverse::Certified {
            bounds: a,
            columns: vec![]
        }
    );
    assert_eq!(
        z.verified_complex_component_inverse(1)?,
        Inverse::Certified {
            bounds: z,
            columns: vec![]
        }
    );
    for (n, p) in [(33, 8), (1, 0), (1, 4097)] {
        let a = DMatrix::from_element(n, n, point(0));
        assert_eq!(
            a.verified_component_inverse(p),
            Err(VerificationError::Limit)
        );
    }
    let z = DMatrix::from_element(17, 17, pair(0, 0));
    assert_eq!(
        z.verified_complex_component_inverse(12),
        Err(VerificationError::Limit)
    );
    let rect = DMatrix::from_element(1, 2, pair(0, 1));
    assert_eq!(
        rect.verified_complex_component_inverse(12),
        Err(VerificationError::System(SolveError::NonSquare {
            rows: 1,
            columns: 2
        }))
    );
    let huge = Axis::singleton(D::new(1, 1025))?;
    let z = DMatrix::from_element(1, 1, Complex::new(point(1), huge));
    assert_eq!(
        z.verified_complex_component_inverse(12),
        Err(VerificationError::Limit)
    );
    Ok(())
}
