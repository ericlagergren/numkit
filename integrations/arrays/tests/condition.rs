//! Condition-number witnesses independent of midpoint elimination.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Complex, Decimal as D, Interval, MAX_EXPONENT, Rational as Q};
use numkit_arrays::{
    ConditionCertificate, ConditionVerification as ResultKind, SolveError, VerificationError,
    VerifiedComplexCondition, VerifiedCondition,
};

type Bounds = Interval<D>;
type Entry = Complex<Bounds>;
type Test = Result<(), Box<dyn std::error::Error>>;
type Outcome = Result<ResultKind, VerificationError>;

macro_rules! adapters {
    ($name:ident, $entry:ty, $method:ident) => {
        fn $name(rows: usize, columns: usize, data: &[$entry]) -> Outcome {
            #[cfg(feature = "ndarray")]
            let nd = ndarray::ArrayView2::from_shape((columns, rows), data)
                .unwrap()
                .t()
                .$method();
            #[cfg(feature = "nalgebra")]
            let na = nalgebra::DMatrix::from_column_slice(rows, columns, data).$method();
            #[cfg(all(feature = "ndarray", feature = "nalgebra"))]
            assert_eq!(nd, na);
            #[cfg(feature = "ndarray")]
            {
                nd
            }
            #[cfg(not(feature = "ndarray"))]
            {
                na
            }
        }
    };
}

adapters!(real, Bounds, verified_condition);
adapters!(complex, Entry, verified_complex_condition);

fn point(x: i128) -> Bounds {
    Bounds::singleton(x.into()).unwrap()
}

fn certificate(outcome: ResultKind) -> Box<ConditionCertificate> {
    let ResultKind::Certified(c) = outcome else {
        panic!("expected a condition bound, got {outcome:?}");
    };
    assert!(c.defect < Q::ONE);
    assert!(c.lower >= Q::ONE && c.lower <= c.upper);
    c
}

// Gaussian integer entries in column-major order. The common input scale
// cancels. Form the inverse by adjugate and conjugate division, independently
// of the library's interleaved real elimination.
type Gaussian = (i128, i128);

fn exact_condition([a, c, b, d]: [Gaussian; 4]) -> Q {
    let norm = |(x, y): Gaussian| x.abs() + y.abs();
    let multiply = |(x, y): Gaussian, (u, v): Gaussian| (x * u - y * v, x * v + y * u);
    let (x, y) = multiply(a, d);
    let (u, v) = multiply(b, c);
    let conjugate = (x - u, v - y);
    let scaled = |z| norm(multiply(z, conjugate));
    let m = (norm(a) + norm(b)).max(norm(c) + norm(d));
    let r = (scaled(d) + scaled(b)).max(scaled(c) + scaled(a));
    let (re, im) = conjugate;
    Q::new(m * r, (re * re + im * im).unsigned_abs()).unwrap()
}

#[test]
fn asymmetric_real_box_and_all_corners() -> Test {
    let mid = [0, 300, 200, 100];
    let radii = [1, 3, 2, 4];
    let data: [_; 4] = core::array::from_fn(|i| {
        Bounds::new(D::new(mid[i] - radii[i], 2), D::new(mid[i] + radii[i], 2)).unwrap()
    });
    let c = certificate(real(2, 2, &data)?);
    assert_eq!(c.matrix_norm_lower, Q::new(393, 100)?);
    assert_eq!(c.matrix_norm_upper, Q::new(407, 100)?);
    assert_eq!(c.midpoint_inverse_norm, Q::new(1, 2)?);
    assert_eq!(c.defect, Q::new(17, 600)?);
    assert_eq!(c.lower, Q::new(1179, 617)?);
    assert_eq!(c.upper, Q::new(1221, 583)?);
    for bits in 0..16 {
        let corner = core::array::from_fn(|i| {
            let sign = if bits & (1 << i) == 0 { -1 } else { 1 };
            (mid[i] + sign * radii[i], 0)
        });
        let expected = exact_condition(corner);
        assert!(c.lower <= expected && expected <= c.upper);
        let points = corner.map(|(a, _)| point(a));
        let result = certificate(real(2, 2, &points)?);
        assert_eq!(result.lower, expected);
        assert_eq!(result.upper, expected);
        assert_eq!(result.defect, Q::ZERO);
    }
    Ok(())
}

#[test]
fn interleaved_norm_and_all_complex_corners() -> Test {
    let mid = [(0, 200), (20, 25), (100, -100), (300, 10)];
    let axis = |x| Bounds::new(D::new(x - 1, 2), D::new(x + 1, 2)).unwrap();
    let data = mid.map(|(a, b)| Entry::new(axis(a), axis(b)));
    let c = certificate(complex(2, 2, &data)?);
    for bits in 0..256 {
        let sign = |i: usize| if bits & (1 << i) == 0 { -1 } else { 1 };
        let corner = core::array::from_fn(|i| (mid[i].0 + sign(2 * i), mid[i].1 + sign(2 * i + 1)));
        let expected = exact_condition(corner);
        assert!(c.lower <= expected && expected <= c.upper);
        let points = corner.map(|(a, b)| Entry::new(point(a), point(b)));
        let result = certificate(complex(2, 2, &points)?);
        assert_eq!(result.lower, expected);
        assert_eq!(result.upper, expected);
    }
    // Realification of 1+i has row sum 2 and inverse row sum 1.
    let one = certificate(complex(1, 1, &[Entry::new(point(1), point(1))])?);
    assert_eq!(one.lower, Q::new(2, 1)?);
    assert_eq!(one.upper, Q::new(2, 1)?);
    Ok(())
}

#[test]
fn strict_contraction_and_singular_midpoints() -> Test {
    for k in [999, 1000, 1001] {
        let x = D::new(k, 3);
        // Every matrix is unit upper triangular, even if q ≥ 1.
        let data = [point(1), point(0), Bounds::new(-&x, x.clone())?, point(1)];
        let outcome = real(2, 2, &data)?;
        let boxes = data.map(|v| Entry::new(v, point(0)));
        assert_eq!(outcome, complex(2, 2, &boxes)?);
        let defect = x.to_rational()?;
        if k < 1000 {
            let c = certificate(outcome);
            assert_eq!(c.defect, defect);
            assert_eq!(c.lower, Q::ONE);
            assert_eq!(c.upper, Q::new(1999, 1)?);
        } else {
            assert_eq!(outcome, ResultKind::Unresolved { defect });
        }
    }
    let data = [point(1), point(0), point(0), Bounds::new(-D::ONE, D::ONE)?];
    let singular = ResultKind::SingularMidpoint { column: 1 };
    assert_eq!(real(2, 2, &data)?, singular);
    let boxes = data.map(|v| Entry::new(v, point(0)));
    assert_eq!(complex(2, 2, &boxes)?, singular);
    Ok(())
}

#[test]
fn ill_conditioned_point_and_scale_invariance() -> Test {
    let value = |e| D::from_parts(false, 1u8.into(), e);
    let huge = Bounds::singleton(value(500)?)?;
    let tiny = Bounds::singleton(value(-500)?)?;
    let x = [huge, point(0), point(0), tiny];
    let y = [
        Bounds::singleton(value(1000)?)?,
        point(0),
        point(0),
        point(1),
    ];
    let expected = value(1000)?.to_rational()?;
    for data in [x, y] {
        let proof = certificate(real(2, 2, &data)?);
        assert_eq!(proof.lower, expected);
        assert_eq!(proof.upper, expected);
        let boxes = data.map(|v| Entry::new(v, point(0)));
        assert_eq!(proof, certificate(complex(2, 2, &boxes)?));
    }
    Ok(())
}

#[test]
fn shape_and_endpoint_limits() -> Test {
    let zi = Entry::new(point(0), point(0));
    let limit = Err(VerificationError::Limit);
    assert_eq!(real(0, 0, &[]), limit);
    assert_eq!(complex(0, 0, &[]), limit);
    let bad = Err(VerificationError::System(SolveError::NonSquare {
        rows: 1,
        columns: 2,
    }));
    assert_eq!(real(1, 2, &[point(1), point(2)]), bad);
    assert_eq!(complex(1, 2, &[zi.clone(), zi.clone()]), bad);
    assert!(real(33, 33, &vec![point(0); 33 * 33]).is_ok());
    assert!(complex(17, 17, &vec![zi; 17 * 17]).is_ok());
    for e in [-1025, 1024] {
        let x = Bounds::singleton(D::from_parts(false, 1u8.into(), e)?)?;
        assert!(real(1, 1, core::slice::from_ref(&x)).is_ok());
        assert!(complex(1, 1, &[Entry::new(point(1), x)]).is_ok());
    }
    let max_x = Bounds::singleton(D::from_parts(false, 1u8.into(), MAX_EXPONENT)?)?;
    assert!(matches!(
        real(1, 1, core::slice::from_ref(&max_x)),
        Err(VerificationError::Arithmetic(_))
    ));
    assert!(matches!(
        complex(1, 1, &[Entry::new(point(1), max_x)]),
        Err(VerificationError::Arithmetic(_))
    ));
    // A zero's extreme scale carries no magnitude and needs no power of ten.
    let zero = Bounds::singleton(D::from_parts(false, 0u8.into(), MAX_EXPONENT)?)?;
    let identity = |n: usize| {
        (0..n * n)
            .map(|i| {
                if i % n == i / n {
                    point(1)
                } else {
                    zero.clone()
                }
            })
            .collect::<Vec<_>>()
    };
    let r = certificate(real(32, 32, &identity(32))?);
    assert_eq!(r.lower, Q::ONE);
    assert_eq!(r.upper, Q::ONE);
    let boxes = identity(16)
        .into_iter()
        .map(|v| Entry::new(v, zero.clone()))
        .collect::<Vec<_>>();
    assert_eq!(r, certificate(complex(16, 16, &boxes)?));
    Ok(())
}
