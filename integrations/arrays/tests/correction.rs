//! Independent rational checks for a user-supplied iteration.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{CorrectionVerification as ResultBox, VerifiedCorrection};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Interval<D>;

fn interval(lo: i128, hi: i128) -> Axis {
    Axis::new(D::new(lo, 1), D::new(hi, 1)).unwrap()
}

fn coefficient(i: usize, j: usize) -> Axis {
    let (a, b) = [[(19, 21), (-12, -8)], [(7, 13), (29, 31)]][i][j];
    interval(a, b)
}

fn rhs(i: usize) -> Axis {
    if i == 0 {
        interval(48, 52)
    } else {
        interval(-21, -19)
    }
}

fn preconditioner(i: usize, j: usize) -> D {
    D::new([[4, 1], [-1, 3]][i][j], 1)
}

fn approximation(i: usize) -> D {
    if i == 0 { D::ONE } else { D::from(-2) }
}

fn absolute(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}

fn corners<V: Index<usize, Output = Axis>>(result: ResultBox<V>, p: usize) -> Test {
    let ResultBox::Certified {
        bounds,
        radius,
        evidence,
    } = result
    else {
        panic!("expected contraction")
    };
    assert_eq!(evidence.defect(), Q::new(9, 25)?);
    assert_eq!(evidence.residual_norm(), Q::new(21, 20)?);
    assert_eq!(radius, Q::new(105, 64)?);
    let mut comparison = vec![vec![Q::ZERO; 2]; 2];
    let mut residual = vec![Q::ZERO; 2];
    // A=[a b; c d], rhs=[s t]. Evaluate all 64 corners directly.
    // Each individual error entry is affine in these six variables.
    for mask in 0..64 {
        let point = |x: Axis, i: usize| {
            let (lo, hi) = x.into_bounds();
            if mask & (1 << i) == 0 { lo } else { hi }
                .to_rational()
                .unwrap()
        };
        let (a, b, c, d) = (
            point(coefficient(0, 0), 0),
            point(coefficient(0, 1), 1),
            point(coefficient(1, 0), 2),
            point(coefficient(1, 1), 3),
        );
        let (s, t) = (point(rhs(0), 4), point(rhs(1), 5));
        let det = &a * &d - &b * &c;
        let x = [
            (&d * &s - &b * &t).checked_div(&det)?,
            (&a * &t - &c * &s).checked_div(&det)?,
        ];
        let two = Q::from_integer(2);
        let (u, v) = (s - &a + &two * &b, t - &c + &two * &d);
        for i in 0..2 {
            let y = approximation(i).to_rational()?;
            let (lo, hi) = bounds[i].as_bounds();
            assert!(lo.to_rational()? <= x[i] && x[i] <= hi.to_rational()?);
            assert!(absolute(&x[i] - y) <= radius);
            let r = preconditioner(i, 0).to_rational()?;
            let w = preconditioner(i, 1).to_rational()?;
            let z = absolute(&r * &u + &w * &v);
            residual[i] = residual[i].clone().max(z);
            for (j, h) in [(&r * &a + &w * &c), (&r * &b + &w * &d)]
                .into_iter()
                .enumerate()
            {
                let delta = Q::from_integer(i128::from(i == j)) - h;
                comparison[i][j] = comparison[i][j].clone().max(absolute(delta));
            }
        }
    }
    assert_eq!(evidence.comparison, comparison);
    assert_eq!(evidence.residual, residual);
    // Applying the row bound once more improves both uniform radii.
    let expected = if p == 1 {
        [interval(-7, 30), interval(-40, -5)]
    } else {
        [
            Axis::new(D::new(-630625, 6), D::new(2630625, 6))?,
            Axis::new(D::new(-346015625, 8), D::new(-53984375, 8))?,
        ]
    };
    for i in 0..2 {
        assert_eq!(bounds[i], expected[i]);
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn reversed_preconditioner_and_approximation() -> Test {
    use ndarray::{Array1, Array2, s};
    let a = Array2::from_shape_fn((2, 2), |(i, j)| coefficient(i, j));
    let b = Array1::from_shape_fn(2, rhs);
    let data = Array2::from_shape_fn((2, 2), |(i, j)| preconditioner(1 - j, i));
    let r = data.slice(s![..,..;-1]).reversed_axes();
    let points = Array1::from_shape_fn(2, |i| approximation(1 - i));
    let y = points.slice(s![..;-1]);
    for p in [1, 18] {
        corners(a.verified_correction(&b, &r, &y, p)?, p)?;
    }
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn stepped_preconditioner_and_approximation() -> Test {
    use nalgebra::{Matrix2, Matrix3, Vector2, Vector3};
    let a = Matrix2::from_fn(coefficient);
    let b = Vector2::new(rhs(0), rhs(1));
    let data = Matrix3::from_fn(|i, j| {
        if i % 2 == 0 && j % 2 == 0 {
            preconditioner(i / 2, j / 2)
        } else {
            D::NAN
        }
    });
    let r = data.view_with_steps((0, 0), (2, 2), (1, 1));
    let points = Vector3::new(approximation(0), D::NAN, approximation(1));
    let y = points.rows_with_step(0, 2, 1);
    for p in [1, 18] {
        corners(a.verified_correction(&b, &r, &y, p)?, p)?;
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn strict_contraction_at_low_output_precision() -> Test {
    use ndarray::{arr1, arr2};
    let a = arr2(&[[interval(10, 10)]]);
    let b = arr1(&[interval(10, 10)]);
    let zero = arr1(&[D::ZERO]);
    let eps = D::new(1, 90);
    let r = D::from(2) - &eps;
    let ResultBox::Certified {
        bounds,
        radius,
        evidence,
    } = a.verified_correction(&b, &arr2(&[[r.clone()]]), &zero, 1)?
    else {
        panic!("q just below one")
    };
    assert_eq!(evidence.defect(), Q::ONE - eps.to_rational()?);
    assert_eq!(radius, r.to_rational()?.checked_div(&eps.to_rational()?)?);
    let upper = D::new(2, -90);
    assert_eq!(bounds[0], Axis::new(-&upper, upper)?);
    // A=I is nonsingular. Even with a perfect approximation the
    // inequality cannot certify a zero or overly large R.
    for r in [D::ZERO, D::from(2), D::from(2) + &eps] {
        let y = arr1(&[D::ONE]);
        let expected = absolute(Q::ONE - r.to_rational()?);
        let ResultBox::Unresolved { evidence } = a.verified_correction(&b, &arr2(&[[r]]), &y, 1)?
        else {
            panic!("q at or above one")
        };
        assert_eq!(evidence.defect(), expected);
        assert_eq!(evidence.residual_norm(), Q::ZERO);
    }
    let singular = arr2(&[[interval(0, 0)]]);
    let ResultBox::Unresolved { evidence } =
        singular.verified_correction(&b, &arr2(&[[D::ONE]]), &zero, 5)?
    else {
        panic!("singular A")
    };
    assert_eq!(evidence.defect(), Q::ONE);
    assert_eq!(evidence.residual_norm(), Q::ONE);
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn exact_cancellation_and_extreme_scales() -> Test {
    use nalgebra::{Matrix2, Vector2};
    let big = D::new(1, -1023);
    let tiny = D::new(1, 1023);
    // M = [[h, h], [0, 1/h]], R = M^-1. For h=10^1023,
    // My cancels large entries and RM mixes both exponent extremes.
    let a = Matrix2::new(
        Axis::singleton(big.clone())?,
        Axis::singleton(big.clone())?,
        interval(0, 0),
        Axis::singleton(tiny.clone())?,
    );
    let r = Matrix2::new(tiny.clone(), -&big, D::new(0, i32::MAX), big);
    let b = Vector2::new(interval(0, 0), Axis::singleton(-tiny)?);
    let y = Vector2::new(D::ONE, -D::ONE);
    let ResultBox::Certified {
        bounds,
        evidence,
        radius,
    } = a.verified_correction(&b, &r, &y, 1)?
    else {
        panic!("exact inverse")
    };
    assert_eq!(evidence.defect(), Q::ZERO);
    assert_eq!(evidence.residual_norm(), Q::ZERO);
    assert_eq!(radius, Q::ZERO);
    assert_eq!(bounds, Vector2::new(interval(10, 10), interval(-10, -10)));
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn cancellation_before_absolute_values() -> Test {
    use ndarray::{arr1, arr2};
    let a = arr2(&[
        [interval(10, 10), interval(10, 10)],
        [interval(0, 0), interval(10, 10)],
    ]);
    let r = arr2(&[[D::ONE, -D::ONE], [D::ZERO, D::ONE]]);
    let x = D::new(12345, 3);
    let b = arr1(&[Axis::singleton(x.clone())?, Axis::singleton(x.clone())?]);
    for y in [D::ZERO, x.clone()] {
        let guess = arr1(&[D::ZERO, y.clone()]);
        let ResultBox::Certified {
            bounds,
            radius,
            evidence,
        } = a.verified_correction(&b, &r, &guess, 2)?
        else {
            panic!("exact inverse")
        };
        assert_eq!(radius, (&x - &y).to_rational()?);
        assert_eq!(evidence.residual, [Q::ZERO, radius]);
        assert_eq!(bounds[0], interval(0, 0));
        // A radius of zero can still require outward rounding of y.
        let lo = if y.is_zero() { -130 } else { 120 };
        assert_eq!(bounds[1], interval(lo, 130));
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn shapes_limits_and_empty() -> Test {
    use ndarray::{Array1, Array2};
    use numkit::ConversionError;
    use numkit_arrays::{CorrectionError as E, SolveError, VerificationError as V};
    let solve = |n, m, k, h, l, j, p| {
        let a = Array2::from_elem((n, m), interval(0, 0));
        let r = Array2::from_elem((k, h), D::ZERO);
        let b = Array1::from_elem(l, interval(0, 0));
        let y = Array1::from_elem(j, D::ZERO);
        a.verified_correction(&b, &r, &y, p)
    };
    let ResultBox::Certified {
        bounds,
        radius,
        evidence,
    } = solve(0, 0, 0, 0, 0, 0, 1)?
    else {
        panic!("empty")
    };
    assert!(bounds.is_empty());
    assert_eq!(radius, Q::ZERO);
    assert_eq!(evidence.defect(), Q::ZERO);
    assert_eq!(evidence.residual_norm(), Q::ZERO);
    assert_eq!(
        solve(1, 2, 1, 1, 1, 1, 1),
        Err(E::Verification(V::System(SolveError::NonSquare {
            rows: 1,
            columns: 2
        })))
    );
    assert_eq!(
        solve(1, 1, 1, 1, 2, 1, 1),
        Err(E::Verification(V::System(SolveError::Length {
            expected: 1,
            actual: 2
        })))
    );
    assert_eq!(
        solve(1, 1, 1, 2, 1, 1, 1),
        Err(E::Preconditioner {
            order: 1,
            actual: (1, 2)
        })
    );
    assert_eq!(
        solve(1, 1, 1, 1, 1, 2, 1),
        Err(E::Approximation {
            expected: 1,
            actual: 2
        })
    );
    assert_eq!(solve(1, 1, 1, 1, 1, 1, 0), Err(E::Verification(V::Limit)));
    for (n, p) in [(33, 1), (1, 4097)] {
        assert!(solve(n, n, n, n, n, n, p).is_ok());
    }
    let a = Array2::from_elem((1, 1), interval(10, 10));
    let b = Array1::from_elem(1, interval(0, 0));
    let oversize = format!("{}e-512", "2".repeat(1025)).parse::<D>()?;
    for bad in [D::NAN, D::NEG_INFINITY, D::INFINITY] {
        for (r, y) in [(bad.clone(), D::ZERO), (D::ZERO, bad)] {
            assert_eq!(
                a.verified_correction(
                    &b,
                    &Array2::from_elem((1, 1), r),
                    &Array1::from_elem(1, y),
                    1
                ),
                Err(E::Verification(V::Arithmetic(ConversionError::NonFinite)))
            );
        }
    }
    for wide in [D::new(1, -1024), D::new(1, 1025), oversize] {
        for (r, y) in [(wide.clone(), D::ZERO), (D::ZERO, wide)] {
            assert!(
                a.verified_correction(
                    &b,
                    &Array2::from_elem((1, 1), r),
                    &Array1::from_elem(1, y),
                    1
                )
                .is_ok()
            );
        }
    }
    Ok(())
}
