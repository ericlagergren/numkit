//! Exact Gaussian-integer witnesses independent of the real block solver.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    ComponentInverseVerification as Inverse, ComponentVerification, Verification,
    VerifiedComplexComponentInverse, VerifiedComplexComponentSolve, VerifiedComplexInverse,
    VerifiedComplexSolve,
};

type BoxEntry = Complex<Interval<D>>;
type Test = Result<(), Box<dyn std::error::Error>>;
type Gaussian = (i128, i128);

// Row-major matrix followed by the right-hand side vector.
// All twelve coordinates vary independently by one hundredth.
const CENTERS: [Gaussian; 6] = [
    (0, 200),
    (100, -100),
    (20, 25),
    (300, 10),
    (200, -20),
    (-40, 165),
];

fn family() -> [BoxEntry; 6] {
    let axis = |x| Interval::new(D::new(x - 1, 2), D::new(x + 1, 2)).unwrap();
    CENTERS.map(|(x, y)| Complex::new(axis(x), axis(y)))
}

fn point(re: i128, im: i128) -> BoxEntry {
    let axis = |x| Interval::singleton(D::from(x)).unwrap();
    Complex::new(axis(re), axis(im))
}

fn minor((a, b): Gaussian, (c, d): Gaussian, (e, f): Gaussian, (g, h): Gaussian) -> Gaussian {
    (a * c - b * d - e * g + f * h, a * d + b * c - e * h - f * g)
}

// Divide Gaussian integers by multiplying by the conjugate.
fn check(bounds: &BoxEntry, (x, y): Gaussian, (a, b): Gaussian) -> Test {
    let denominator = (a * a + b * b).unsigned_abs();
    for (axis, numerator) in [(&bounds.re, x * a + y * b), (&bounds.im, y * a - x * b)] {
        let q = Q::new(numerator, denominator)?;
        let (lo, hi) = axis.as_bounds();
        assert!(
            lo.to_rational()? <= q && q <= hi.to_rational()?,
            "{lo} <= {q} <= {hi}"
        );
    }
    Ok(())
}

fn corners(
    solve: Verification<impl Index<usize, Output = BoxEntry>>,
    component: ComponentVerification<impl Index<usize, Output = BoxEntry>>,
    inverse: Verification<impl Index<(usize, usize), Output = BoxEntry>>,
    component_inverse: Inverse<impl Index<(usize, usize), Output = BoxEntry>>,
) -> Test {
    let Verification::Certified {
        bounds: x,
        defect,
        radius,
    } = solve
    else {
        panic!("solve did not contract")
    };
    let ComponentVerification::Certified { bounds: tight, .. } = component else {
        panic!("componentwise inclusion failed")
    };
    for i in 0..2 {
        assert!(x[i].re.encloses(tight[i].re.clone()));
        assert!(x[i].im.encloses(tight[i].im.clone()));
    }
    let Verification::Certified {
        bounds: r,
        defect: q,
        radius: rho,
    } = inverse
    else {
        panic!("inverse did not contract")
    };
    assert_eq!(defect, q);
    assert!(defect > Q::ZERO && defect < Q::ONE);
    assert!(radius > Q::ZERO && rho > Q::ZERO);
    let Inverse::Certified {
        bounds: enclosed,
        columns,
    } = component_inverse
    else {
        panic!("expected componentwise inverse inclusion");
    };
    assert_eq!(columns.len(), 2);
    for i in 0..2 {
        for j in 0..2 {
            assert!(r[(i, j)].re.encloses(enclosed[(i, j)].re.clone()));
            assert!(r[(i, j)].im.encloses(enclosed[(i, j)].im.clone()));
        }
    }
    for mask in 0..4096 {
        let mut bits = mask;
        let mut vary = |n| {
            let v = if bits & 1 == 0 { n - 1 } else { n + 1 };
            bits >>= 1;
            v
        };
        let [a, b, c, d, e, f] = CENTERS.map(|(re, im)| (vary(re), vary(im)));
        let det = minor(a, d, b, c);
        check(&x[0], minor(e, d, b, f), det)?;
        check(&x[1], minor(a, f, e, c), det)?;
        check(&tight[0], minor(e, d, b, f), det)?;
        check(&tight[1], minor(a, f, e, c), det)?;
        if mask < 256 {
            for (i, (u, v)) in [d, (-b.0, -b.1), (-c.0, -c.1), a].into_iter().enumerate() {
                check(&r[(i / 2, i % 2)], (100 * u, 100 * v), det)?;
                check(&enclosed[(i / 2, i % 2)], (100 * u, 100 * v), det)?;
            }
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn transposed_and_reversed() -> Test {
    use ndarray::{arr1, arr2, s};
    let [a, b, c, d, e, f] = family();
    let m = arr2(&[[a, c], [b, d]]);
    let rhs = arr1(&[f, e]);
    for p in [1, 24] {
        corners(
            m.t().verified_complex_solve(&rhs.slice(s![..;-1]), p)?,
            m.t()
                .verified_complex_component_solve(&rhs.slice(s![..;-1]), p)?,
            m.t().verified_complex_inverse(p)?,
            m.t().verified_complex_component_inverse(p)?,
        )?;
    }
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn fixed_matrix_and_dynamic_vector() -> Test {
    use nalgebra::{DVector, Matrix2};
    let [a, b, c, d, e, f] = family();
    let m = Matrix2::new(a, b, c, d);
    let rhs = DVector::from_vec(vec![e, f]);
    for p in [1, 24] {
        corners(
            m.verified_complex_solve(&rhs, p)?,
            m.verified_complex_component_solve(&rhs, p)?,
            m.verified_complex_inverse(p)?,
            m.verified_complex_component_inverse(p)?,
        )?;
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn defect_radius_and_midpoint_columns() -> Test {
    use ndarray::{arr1, arr2};
    let mut z = point(0, 0);
    z.im = Interval::new(D::from(2), D::from(4))?;
    let m = arr2(&[[z]]);
    let rhs = arr1(&[point(2, -1)]);
    let Verification::Certified {
        bounds,
        defect,
        radius,
    } = m.verified_complex_solve(&rhs, 4)?
    else {
        panic!()
    };
    assert_eq!(defect, Q::new(1, 3)?);
    assert_eq!(radius, Q::new(1, 3)?);
    check(&bounds[0], (2, -1), (0, 2))?;
    check(&bounds[0], (2, -1), (0, 4))?;
    let Verification::Certified { defect, radius, .. } = m.verified_complex_inverse(4)? else {
        panic!()
    };
    assert_eq!(defect, Q::new(1, 3)?);
    assert_eq!(radius, Q::new(1, 6)?);
    let singular = arr2(&[[point(0, 1), point(1, 1)], [point(-1, 0), point(-1, 1)]]);
    assert_eq!(
        singular.verified_complex_inverse(10)?,
        Verification::SingularMidpoint { column: 1 }
    );
    let mut z = point(0, 0);
    z.im = Interval::new(D::ZERO, D::from(2))?;
    let m = arr2(&[[z]]);
    assert_eq!(
        m.verified_complex_inverse(10)?,
        Verification::Unresolved { defect: Q::ONE }
    );
    assert_eq!(
        m.verified_complex_solve(&rhs, 10)?,
        Verification::Unresolved { defect: Q::ONE }
    );
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn exact_empty_shapes_and_limits() -> Test {
    use nalgebra::{DMatrix, DVector};
    use numkit_arrays::{SolveError, VerificationError};
    let matrix = |n, m| DMatrix::from_element(n, m, point(0, 1));
    let rhs = DVector::from_vec(vec![point(1, 2)]);
    let Verification::Certified {
        bounds,
        defect,
        radius,
    } = matrix(1, 1).verified_complex_solve(&rhs, 1)?
    else {
        panic!()
    };
    assert_eq!(bounds[0], point(2, -1));
    assert_eq!((defect, radius), (Q::ZERO, Q::ZERO));
    let Verification::Certified {
        bounds,
        defect,
        radius,
    } = matrix(0, 0).verified_complex_inverse(4096)?
    else {
        panic!()
    };
    assert_eq!(bounds.shape(), (0, 0));
    assert_eq!((defect, radius), (Q::ZERO, Q::ZERO));
    assert_eq!(
        matrix(2, 1).verified_complex_inverse(8),
        Err(VerificationError::System(SolveError::NonSquare {
            rows: 2,
            columns: 1
        }))
    );
    assert_eq!(
        matrix(2, 2).verified_complex_solve(&rhs, 8),
        Err(VerificationError::System(SolveError::Length {
            expected: 2,
            actual: 1
        }))
    );
    for (n, p) in [(17, 2), (1, 0), (1, 4097)] {
        assert_eq!(
            matrix(n, n).verified_complex_inverse(p),
            Err(VerificationError::Limit)
        );
    }
    let mut huge = matrix(1, 1);
    huge[(0, 0)].im = Interval::singleton(D::new(1, 1025))?;
    assert_eq!(
        huge.verified_complex_inverse(10),
        Err(VerificationError::Limit)
    );
    Ok(())
}
