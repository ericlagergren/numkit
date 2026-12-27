//! Rational splines on unequal grids and independent SciPy reference values.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, CubicSpline as S, Rational as Q};

type Test = Result<(), ConversionError>;

fn point((x, y): (i128, i128)) -> (Q, Q) {
    (Q::from_integer(x), Q::from_integer(y))
}

#[test]
fn scipy_natural_and_akima() -> Test {
    // scipy 1.17.0 CubicSpline(bc_type="natural") and Akima1DInterpolator.
    // Recover small ratios with Fraction(v).limit_denominator(10**6).
    let samples = [(-3, 2), (-2, 5), (1, 6), (3, 5), (7, 0), (8, -2)].map(point);
    let natural = S::natural(&samples)?;
    let akima = S::akima(&samples)?;
    for (s, slopes, midpoints) in [
        (
            natural,
            [
                (70877, 21192),
                (24487, 10596),
                (-11047, 21192),
                (-6743, 10596),
                (-10009, 5298),
                (-21779, 10596),
            ],
            [
                (205093, 56512),
                (370837, 56512),
                (156221, 28256),
                (22085, 7064),
                (-27669, 28256),
            ],
        ),
        (
            akima,
            [(13, 3), (61, 63), (-13, 41), (-17, 19), (-13, 8), (-19, 8)],
            [(247, 63), (10301, 1722), (4397, 779), (871, 304), (-29, 32)],
        ),
    ] {
        for (((x, y), m), (a, b)) in samples.iter().zip(s.slopes()).zip(slopes) {
            assert_eq!(*m, Q::new(a, b)?);
            assert_eq!(s.at_with_derivative(x)?, (y.clone(), m.clone()));
        }
        for ([l, r], (a, b)) in samples.array_windows::<2>().zip(midpoints) {
            let x = (&l.0 + &r.0) / Q::from_integer(2);
            assert_eq!(s.at(&x)?, Q::new(a, b)?);
        }
    }
    Ok(())
}

#[test]
fn clamped_reproduces_a_cubic_even_on_equal_ordinates() -> Test {
    // x³ - x vanishes at three separate knots. These segments are not constant.
    let r = Q::from_integer;
    for grid in [&[-1i128, 1][..], &[-4, -1, 0, 1, 2, 6][..]] {
        let points: Vec<_> = grid.iter().map(|&x| point((x, x * x * x - x))).collect();
        let slope = |x: &Q| r(3) * x * x - Q::ONE;
        let start = &points.first().ok_or(ConversionError::Invalid)?.0;
        let end = &points.last().ok_or(ConversionError::Invalid)?.0;
        let spline = S::clamped(&points, &slope(start), &slope(end))?;
        for i in -32..=48 {
            let x = Q::new(i, 8)?;
            if &x < start || &x > end {
                continue;
            }
            assert_eq!(
                spline.at_with_derivative(&x)?,
                (&x * &x * &x - &x, slope(&x))
            );
        }
    }
    Ok(())
}

#[test]
fn matching_second_derivatives() -> Test {
    let samples = [(-30, 1), (-15, -5), (-14, 4), (2, 6), (8, 2)].map(point);
    let r = Q::from_integer;
    let s = S::natural(&samples)?;
    let mut curvature = Q::ZERO;
    for ([l, h], [a, b]) in samples
        .array_windows::<2>()
        .zip(s.slopes().array_windows::<2>())
    {
        let width = &h.0 - &l.0;
        let slope = (&h.1 - &l.1) / &width;
        assert_eq!((r(6) * &slope - r(4) * a - r(2) * b) / &width, curvature);
        curvature = (r(2) * a + r(4) * b - r(6) * slope) / width;
    }
    assert_eq!(curvature, Q::ZERO);
    Ok(())
}

#[test]
fn domain_line_and_zero_weight_rules() -> Test {
    let samples = [(0, 0), (2, 1), (4, 2), (7, 6), (10, 10)].map(point);
    let local = S::akima(&samples)?;
    assert_eq!(
        local.at_with_derivative(&Q::from_integer(4))?.1,
        Q::new(11, 12)?
    );
    let linear = [(0, 1), (3, 7)].map(point);
    for table in [S::natural(&linear)?, S::akima(&linear)?] {
        assert_eq!(table.at_with_derivative(&Q::ONE)?, point((3, 2)));
        assert_eq!(table.at(&-Q::ONE), Err(ConversionError::Range));
        assert_eq!(table.at(&Q::from_integer(4)), Err(ConversionError::Range));
    }
    for bad in [
        vec![],
        vec![(0, 1)],
        vec![(2, 3), (2, 4)],
        vec![(4, 0), (1, 0)],
    ] {
        let points: Vec<_> = bad.into_iter().map(point).collect();
        for result in [
            S::natural(&points),
            S::clamped(&points, &Q::ONE, &Q::ONE),
            S::akima(&points),
        ] {
            assert!(matches!(result, Err(ConversionError::Invalid)));
        }
    }
    Ok(())
}
