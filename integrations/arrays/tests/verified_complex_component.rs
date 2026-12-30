//! Exact coordinate certificates for nonsymmetric complex families.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    ComponentVerification as Component, Verification, VerifiedComplexComponentSolve,
    VerifiedComplexSolve,
};

type Entry = Complex<Interval<D>>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(re: i128, im: i128) -> Entry {
    let axis = |n| Interval::singleton(D::from(n)).unwrap();
    Complex::new(axis(re), axis(im))
}

// A = [[i, u], [iv, 1]], b = [i, 2]. The midpoint inverse rotates
// the first row. The block comparison matrix has B² = I/4.
fn family() -> [Entry; 6] {
    let mut u = point(0, 0);
    u.re = Interval::new(D::from(-2), D::from(2)).unwrap();
    let mut iv = point(0, 0);
    iv.im = Interval::new(D::new(-125, 3), D::new(125, 3)).unwrap();
    [point(0, 1), u, iv, point(1, 0), point(0, 1), point(2, 0)]
}

fn scaled<V: Index<usize, Output = Entry>>(out: Component<V>, uniform: Verification<V>) -> Test {
    let Verification::Unresolved { defect } = uniform else {
        panic!("expected a failed uniform test");
    };
    assert_eq!(defect, Q::from_integer(2));
    let Component::Certified {
        bounds,
        certificate: c,
    } = out
    else {
        panic!("expected strict inclusion");
    };
    assert_eq!(c.center, [Q::ONE, Q::ZERO, Q::from_integer(2), Q::ZERO]);
    assert_eq!(
        c.radii,
        [Q::new(1, 3)?, Q::new(16, 3)?, Q::new(2, 3)?, Q::new(1, 6)?]
    );
    let two = Q::from_integer(2);
    let eighth = Q::new(1, 8)?;
    // Reconstruct z + Bx directly from the original rectangles.
    let image = |x: &[Q]| {
        [
            &two * &x[3],
            &two * (&two + &x[2]),
            &eighth * &x[1],
            &eighth * (Q::ONE + &x[0]),
        ]
    };
    assert_eq!(image(&c.radii).as_slice(), c.radii);
    assert_eq!(image(&c.test_radii).as_slice(), c.image_radii);
    for i in 0..4 {
        assert!(c.test_radii[i] > Q::ZERO);
        assert!(c.image_radii[i] < c.test_radii[i]);
    }

    // For u = U/16, v = V/64, the solution is (1+2iu, 2−iv)/(1−uv).
    // Check both complex residuals over integers, then check inclusion
    // in the unrounded evidence and in the returned decimal rectangles.
    let axes = [&bounds[0].re, &bounds[0].im, &bounds[1].re, &bounds[1].im];
    let mut hits = [0; 4];
    for u in -32i128..=32 {
        for v in -8i128..=8 {
            let d = 1024 - u * v;
            let [a, b, f, g] = [1024, 128 * u, 2048, -16 * v];
            assert!(d > 0);
            assert_eq!((-16 * b + u * f, 16 * a + u * g), (0, 16 * d));
            assert_eq!((64 * f - v * b, 64 * g + v * a), (128 * d, 0));
            for (i, n) in [a, b, f, g].into_iter().enumerate() {
                let witness = Q::new(n, d.unsigned_abs())?;
                let (lo, hi) = axes[i].as_bounds();
                assert!(lo.to_rational()? <= witness && witness <= hi.to_rational()?);
                let (y, r) = (&c.center[i], &c.radii[i]);
                assert!(y - r <= witness && witness <= y + r);
                if y - r == witness || y + r == witness {
                    hits[i] += 1;
                }
            }
        }
    }
    assert_eq!(hits, [2; 4]);
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn transposed_matrix_and_reversed_vector() -> Test {
    use ndarray::{arr1, arr2, s};

    let [a, b, c, d, e, f] = family();
    let data = arr2(&[[a, c], [b, d]]);
    let rhs = arr1(&[f, e]);
    let (m, x) = (data.t(), rhs.slice(s![..;-1]));
    for p in [1, 24] {
        scaled(
            m.verified_complex_component_solve(&x, p)?,
            m.verified_complex_solve(&x, p)?,
        )?;
    }
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn fixed_rectangles_dynamic_rhs() -> Test {
    use nalgebra::{DVector, Matrix2};

    let [a, b, c, d, e, f] = family();
    let m = Matrix2::new(a, b, c, d);
    let x = DVector::from_vec(vec![e, f]);
    for p in [1, 24] {
        scaled(
            m.verified_complex_component_solve(&x, p)?,
            m.verified_complex_solve(&x, p)?,
        )?;
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn singular_midpoint_and_unresolved_comparison() -> Test {
    use ndarray::{arr1, arr2};

    let singular = arr2(&[[point(0, 1), point(1, 1)], [point(-1, 0), point(-1, 1)]]);
    let rhs = arr1(&[point(1, 0), point(0, 0)]);
    assert_eq!(
        singular.verified_complex_component_solve(&rhs, 8)?,
        Component::SingularMidpoint { column: 1 }
    );
    // Midpoint i is invertible, but the imaginary interval contains
    // zero. Even a zero right-hand side cannot certify uniqueness.
    let mut z = point(0, 0);
    z.im = Interval::new(D::ZERO, D::from(2))?;
    assert_eq!(
        arr2(&[[z]]).verified_complex_component_solve(&arr1(&[point(0, 0)]), 8)?,
        Component::Unresolved
    );
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn empty_maximum_order_and_preflight() -> Test {
    use nalgebra::{DMatrix, DVector};
    use numkit_arrays::{SolveError, VerificationError};

    let matrix = |n, m| DMatrix::from_fn(n, m, |i, j| point(0, i128::from(i == j)));
    let rhs = |n| DVector::from_element(n, point(2, 3));
    for n in [0, 16] {
        let Component::Certified {
            bounds,
            certificate,
        } = matrix(n, n).verified_complex_component_solve(&rhs(n), 4096)?
        else {
            panic!("expected exact point solution");
        };
        assert_eq!(bounds, DVector::from_element(n, point(3, -2)));
        assert_eq!(certificate.center.len(), 2 * n);
        assert_eq!(certificate.radii, vec![Q::ZERO; 2 * n]);
    }
    assert_eq!(
        matrix(2, 1).verified_complex_component_solve(&rhs(2), 7),
        Err(VerificationError::System(SolveError::NonSquare {
            rows: 2,
            columns: 1
        }))
    );
    assert_eq!(
        matrix(2, 2).verified_complex_component_solve(&rhs(1), 7),
        Err(VerificationError::System(SolveError::Length {
            expected: 2,
            actual: 1
        }))
    );
    assert_eq!(
        matrix(1, 1).verified_complex_component_solve(&rhs(1), 0),
        Err(VerificationError::Limit)
    );
    for (n, p) in [(17, 7), (1, 4097)] {
        assert!(
            matrix(n, n)
                .verified_complex_component_solve(&rhs(n), p)
                .is_ok()
        );
    }
    let mut huge = matrix(1, 1);
    huge[(0, 0)].re = Interval::singleton(D::new(1, 1025))?;
    assert!(huge.verified_complex_component_solve(&rhs(1), 9).is_ok());
    Ok(())
}
