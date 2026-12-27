//! Exact interpolation, shape preservation and knot derivatives.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, PchipTable, Rational as R};

type Result = core::result::Result<(), ConversionError>;

fn point((x, y): (i128, i128)) -> (R, R) {
    (R::from_integer(x), R::from_integer(y))
}

#[test]
fn nonuniform_reference_values_and_slopes() -> Result {
    // SciPy 1.17.0 PchipInterpolator(x, y), sampled with nu=0 and nu=1.
    // Recover the small ratios with Fraction(value).limit_denominator(10**7).
    let points = [(-3, 2), (-2, 5), (1, 6), (3, 5), (7, 0), (8, -2)].map(point);
    let table = PchipTable::new(&points)?;
    let slopes = [
        R::new(11, 3)?,
        R::new(9, 13)?,
        R::ZERO,
        R::new(-15, 22)?,
        R::new(-50, 31)?,
        R::new(-43, 20)?,
    ];
    assert_eq!(table.slopes(), slopes);
    for ((x, y), m) in points.iter().zip(slopes) {
        assert_eq!(table.at(x)?, *y);
        assert_eq!(table.at_with_derivative(x)?, (y.clone(), m));
    }
    for (x, value, slope) in [
        (R::new(-11, 4)?, R::new(307, 104)?, R::new(50, 13)?),
        (R::new(-1, 2)?, R::new(599, 104)?, R::new(17, 52)?),
        (R::new(5, 2)?, R::new(3765, 704)?, R::new(-243, 352)?),
        (
            R::from_integer(4),
            R::new(22575, 5456)?,
            R::new(-1405, 1364)?,
        ),
        (R::new(15, 2)?, R::new(-4627, 4960)?, R::new(-5107, 2480)?),
    ] {
        assert_eq!(table.at(&x)?, value);
        assert_eq!(table.at_with_derivative(&x)?, (value, slope));
    }
    Ok(())
}

#[test]
fn limited_end_slopes_and_local_extrema() -> Result {
    for sign in [-1, 1] {
        // Both raw end estimates have the right sign but exceed three
        // times the outer secant. The interior knots are turning points.
        let points = [(0, 0), (1, sign), (2, -9 * sign), (3, -8 * sign)].map(point);
        let table = PchipTable::new(&points)?;
        let limit = R::from_integer(3 * sign);
        assert_eq!(table.slopes(), [limit.clone(), R::ZERO, R::ZERO, limit]);
        assert_eq!(table.at(&R::new(1, 2)?)?, R::new(7 * sign, 8)?);
        assert_eq!(table.at(&R::new(5, 2)?)?, R::new(-71 * sign, 8)?);

        // A steep middle interval pulls both end estimates across zero.
        let points = [(0, 0), (1, sign), (2, 11 * sign), (3, 12 * sign)].map(point);
        let table = PchipTable::new(&points)?;
        let inner = R::new(20 * sign, 11)?;
        assert_eq!(table.slopes(), [R::ZERO, inner.clone(), inner, R::ZERO]);
    }
    Ok(())
}

#[test]
fn monotone_pieces_and_matching_one_sided_slopes() -> Result {
    // Cover all rising, falling and flat transitions on an uneven grid.
    for pattern in 0..81 {
        let mut digits = pattern;
        let points = [-3, 0, 1, 5].map(|x| {
            let y = digits % 3;
            digits /= 3;
            point((x, y))
        });
        let table = PchipTable::new(&points)?;
        for ((x0, y0), (x1, y1)) in points.iter().zip(points.iter().skip(1)) {
            let h = x1 - x0;
            let mut last = y0.clone();
            for k in 1..=12 {
                let x = x0 + &h * R::new(k, 12)?;
                let (value, slope) = table.at_with_derivative(&x)?;
                if y0 <= y1 {
                    assert!(last <= value && value <= *y1 && slope >= R::ZERO);
                }
                if y0 >= y1 {
                    assert!(last >= value && value >= *y1 && slope <= R::ZERO);
                }
                last = value;
            }
            // Four equally spaced values determine a cubic. The one-sided
            // four-point derivative formulas are exact on each piece.
            let a = table.at(&(x0 + &h / R::from_integer(3)))?;
            let b = table.at(&(x1 - &h / R::from_integer(3)))?;
            let twice_h = &h + &h;
            let left = R::from_integer(-11) * y0 + R::from_integer(18) * &a
                - R::from_integer(9) * &b
                + R::from_integer(2) * y1;
            let right = R::from_integer(11) * y1 - R::from_integer(18) * &b
                + R::from_integer(9) * &a
                - R::from_integer(2) * y0;
            assert_eq!(left / &twice_h, table.at_with_derivative(x0)?.1);
            assert_eq!(right / twice_h, table.at_with_derivative(x1)?.1);
        }
    }
    Ok(())
}

#[test]
fn two_points_give_a_line_on_the_closed_domain() -> Result {
    let points = [(R::new(1, 5)?, R::new(2, 5)?), (R::new(4, 5)?, -R::ONE)];
    let table = PchipTable::new(&points)?;
    let slope = R::new(-7, 3)?;
    assert_eq!(table.slopes(), [slope.clone(), slope.clone()]);
    assert_eq!(
        table.at_with_derivative(&R::new(1, 2)?)?,
        (R::new(-3, 10)?, slope)
    );
    for (x, y) in &points {
        assert_eq!(table.at(x)?, *y);
    }
    for x in [R::ZERO, R::ONE] {
        assert_eq!(table.at(&x), Err(ConversionError::Range));
        assert_eq!(table.at_with_derivative(&x), Err(ConversionError::Range));
    }
    Ok(())
}

#[test]
fn coordinates_closer_than_binary_float_resolution() -> Result {
    let step = R::from_integer(2).checked_powi(-400)?;
    let points = [
        (R::ONE, R::ZERO),
        (R::ONE + &step, R::new(1, 3)?),
        (R::ONE + &step + &step, R::new(4, 3)?),
    ];
    let table = PchipTable::new(&points)?;
    let x = R::ONE + &step * R::new(1, 2)?;
    assert_eq!(
        table.at_with_derivative(&x)?,
        (R::new(5, 48)?, R::new(3, 8)? / step)
    );
    Ok(())
}

#[test]
fn reject_invalid_grids() {
    let points = [(0, 0), (1, 1), (2, 2), (2, 3)].map(point);
    for grid in [&[][..], &points[..1], &points, &[(1, 0), (0, 1)].map(point)] {
        assert!(matches!(
            PchipTable::new(grid),
            Err(ConversionError::Invalid)
        ));
    }
}
