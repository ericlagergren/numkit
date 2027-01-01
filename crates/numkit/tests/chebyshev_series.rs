//! Clenshaw evaluation, exact derivatives and uniform truncation errors.
#![cfg(all(feature = "poly", feature = "solve"))]

use numkit::{
    ConversionError, Rational as Q, RationalPolynomial,
    orthogonal::{ChebyshevSeries, MAX_DEGREE, chebyshev_t, chebyshev_u},
};

type Test = Result<(), ConversionError>;

#[test]
fn basis_and_derivative_including_endpoints() -> Test {
    for n in 0..=12 {
        let mut terms = vec![Q::ZERO; n as usize + 1];
        terms[0] = Q::ONE;
        let series = ChebyshevSeries::new(&terms)?;
        for i in -4..=4 {
            let x = Q::new(i, 3)?;
            let derivative = if n == 0 {
                Q::ZERO
            } else {
                Q::from_integer(i128::from(n)) * chebyshev_u(n - 1, &x)?
            };
            let value = chebyshev_t(n, &x)?;
            assert_eq!(series.evaluate(&x), value);
            assert_eq!(series.evaluate_with_derivative(&x), (value, derivative));
        }
    }
    Ok(())
}

#[test]
fn compare_to_power_basis_and_truncate() -> Test {
    let terms = [
        Q::new(-5, 11)?,
        Q::new(3, 8)?,
        Q::ZERO,
        Q::new(7, 9)?,
        Q::new(-17, 21)?,
        Q::from_integer(13),
        Q::new(1, 5)?,
    ];
    let series = ChebyshevSeries::new(&terms)?;
    let poly = RationalPolynomial::from_chebyshev(&terms);
    assert_eq!(poly.to_chebyshev(), terms);
    for degree in 0..=6 {
        let cut = series.truncate(degree);
        assert_eq!(cut.series.coefficients(), &terms[6 - degree as usize..]);
        for i in -16..=16 {
            let x = Q::new(i, 16)?;
            let (f, df) = series.evaluate_with_derivative(&x);
            assert_eq!(f, series.evaluate(&x));
            assert_eq!(poly.evaluate_with_derivative(&x), (f.clone(), df.clone()));
            let (g, dg) = cut.series.evaluate_with_derivative(&x);
            let diff = f - g;
            let slope = df - dg;
            assert!(-&cut.value_error <= diff && diff <= cut.value_error);
            assert!(-&cut.derivative_error <= slope && slope <= cut.derivative_error);
        }
    }
    Ok(())
}

#[test]
fn sharp_bounds_at_one_and_full_constant() -> Test {
    // At x = 1, every discarded term and derivative has the same sign.
    let terms = [Q::from_integer(-2), Q::from_integer(-3), -Q::ONE, Q::ONE];
    let series = ChebyshevSeries::new(&terms)?;
    let cut = series.truncate(0);
    assert_eq!(cut.value_error, Q::from_integer(6));
    assert_eq!(cut.derivative_error, Q::from_integer(31));
    let (value, slope) = series.evaluate_with_derivative(&Q::ONE);
    assert_eq!(Q::ONE - value, cut.value_error);
    assert_eq!(-slope, cut.derivative_error);
    assert_eq!(
        cut.series.evaluate_with_derivative(&Q::ZERO),
        (Q::ONE, Q::ZERO)
    );
    Ok(())
}

#[test]
fn empty_zero_padding_and_wide_degrees() -> Test {
    let empty = ChebyshevSeries::new(&[])?;
    assert_eq!(empty.evaluate_with_derivative(&Q::ONE), (Q::ZERO, Q::ZERO));
    assert_eq!(empty.truncate(0).series, empty);
    let padded = [Q::ZERO, Q::ZERO, Q::ONE];
    assert_eq!(ChebyshevSeries::new(&padded)?.evaluate(&-Q::ONE), Q::ONE);
    let degree = MAX_DEGREE + 1;
    let mut terms = vec![Q::ZERO; degree as usize + 1];
    let padded = ChebyshevSeries::new(&terms)?;
    assert_eq!(padded.evaluate(&Q::ONE), Q::ZERO);
    terms[0] = Q::ONE;
    let series = ChebyshevSeries::new(&terms)?;
    let full = series.truncate(u32::MAX);
    assert_eq!(full.series, series);
    assert_eq!(
        (full.value_error, full.derivative_error),
        (Q::ZERO, Q::ZERO)
    );
    let n = i128::from(degree);
    let cut = series.truncate(degree - 1);
    assert_eq!(cut.series.coefficients().len(), degree as usize);
    assert_eq!(cut.value_error, Q::ONE);
    assert_eq!(cut.derivative_error, Q::from_integer(n * n));
    assert_eq!(series.truncate(degree).series, series);
    assert_eq!(series.evaluate(&-Q::ONE), -Q::ONE);
    assert_eq!(
        series.evaluate_with_derivative(&Q::ONE),
        (Q::ONE, Q::from_integer(n * n))
    );
    assert_eq!(series.truncate(0).derivative_error, Q::from_integer(n * n));
    Ok(())
}
