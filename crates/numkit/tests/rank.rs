//! Compare sorted ranks and prefix counts against direct pair enumeration.

#![cfg(feature = "stats")]

use numkit::{
    Context, ConversionError, Decimal, Dpd64, Fixed32, QuadraticSurd, Rational, Rational64, d32,
    d64,
    rank::{kendall_tau_b, spearman},
};

type Test = Result<(), Box<dyn std::error::Error>>;

/// Twice the midrank, by comparing each observation to every other one.
fn midranks(x: &[i32]) -> Vec<i128> {
    x.iter()
        .map(|a| {
            1 + x
                .iter()
                .map(|b| i128::from(b < a) + i128::from(b <= a))
                .sum::<i128>()
        })
        .collect()
}

/// Pearson's determinants equal the sums of all pairwise difference
/// products. For Kendall, replace each difference with its sign.
fn direct(x: &[i128], y: &[i128], signs: bool) -> Result<QuadraticSurd, ConversionError> {
    let difference = |d: i128| if signs { d.signum() } else { d };
    let (mut xx, mut xy, mut yy) = (0, 0, 0);
    for (i, (a, b)) in x.iter().zip(y).enumerate() {
        for (c, d) in x.iter().zip(y).take(i) {
            let u = difference(a - c);
            let v = difference(b - d);
            xx += u * u;
            xy += u * v;
            yy += v * v;
        }
    }
    if xx == 0 || yy == 0 {
        return Err(ConversionError::DivisionByZero);
    }
    QuadraticSurd::new(
        Rational::ZERO,
        Rational::from_integer(xy),
        Rational::new(1, (xx * yy) as u128)?,
    )
}

#[test]
fn all_ternary_columns_through_four_rows() {
    for n in 1..=4 {
        let cases: Vec<_> = (0..3i32.pow(n))
            .map(|index| {
                let raw: Vec<i32> = (0..n).map(|p| index / 3i32.pow(p) % 3).collect();
                let input: Vec<_> = raw.iter().copied().map(Fixed32::<0>::from_raw).collect();
                let values: Vec<i128> = raw.iter().copied().map(i128::from).collect();
                (input, values, midranks(&raw))
            })
            .collect();
        for (x, a, u) in &cases {
            for (y, b, v) in &cases {
                assert_eq!(spearman(x, y), direct(u, v, false), "{a:?} {b:?}");
                assert_eq!(kendall_tau_b(x, y), direct(a, b, true), "{a:?} {b:?}");
            }
        }
    }
}

#[test]
fn joint_and_one_sided_ties() -> Test {
    // One jointly tied pair and one additional tie on each axis.
    let mut x = [1, 2, 2, 3, 4, 4].map(Rational64::from_integer);
    let mut y = [4, 3, 3, 1, 1, 2].map(Decimal::from);
    let rho = QuadraticSurd::from(Rational::new(-19, 22)?);
    let tau = QuadraticSurd::from(Rational::new(-10, 13)?);
    for _ in 0..x.len() {
        assert_eq!(spearman(&x, &y)?, rho);
        assert_eq!(spearman(&y, &x)?, rho);
        assert_eq!(kendall_tau_b(&x, &y)?, tau);
        assert_eq!(kendall_tau_b(&y, &x)?, tau);
        x.rotate_left(1);
        y.rotate_left(1);
    }
    Ok(())
}

#[test]
fn signed_zero_quantum_and_irrational_results() -> Test {
    let x = [
        "-0".parse::<d64>()?,
        "0.00".parse()?,
        d64::ONE,
        "1.00".parse()?,
        "2".parse()?,
    ];
    let y = [
        "1".parse::<Dpd64>()?,
        "1.0".parse()?,
        "2".parse()?,
        "3".parse()?,
        "4".parse()?,
    ];
    let rho = spearman(&x, &y)?;
    let tau = kendall_tau_b(&x, &y)?;
    assert_eq!(rho, QuadraticSurd::sqrt(Rational::new(18, 19)?)?);
    assert_eq!(tau, QuadraticSurd::sqrt(Rational::new(8, 9)?)?);
    assert_eq!(spearman(&x, &y.map(|v| -v))?, -&rho);
    assert_eq!(kendall_tau_b(&x, &y.map(|v| -v))?, -&tau);
    assert!(!rho.to_f64().is_exact());
    let mut cx = Context::new(20)?;
    let bounds = tau.enclose(&mut cx)?;
    for (mode, value) in [
        (numkit::Rounding::Floor, "0.942809041582"),
        (numkit::Rounding::Ceiling, "0.942809041583"),
    ] {
        let target = Context::new(12)?.with_rounding(mode);
        assert_eq!(bounds.try_round_with(&target)?, Some(value.parse()?));
    }
    Ok(())
}

#[test]
fn exact_ordering_beyond_float_precision() -> Test {
    let x = [
        "1".parse::<Decimal>()?,
        "1.000000000000000000001".parse()?,
        "1e3000".parse()?,
    ];
    let y = [Rational::new(1, 3)?, Rational::new(2, 3)?, Rational::ONE];
    assert_eq!(spearman(&x, &y)?.as_rational(), Some(&Rational::ONE));
    assert_eq!(kendall_tau_b(&x, &y)?.as_rational(), Some(&Rational::ONE));
    Ok(())
}

#[test]
fn reject_invalid_pairs() {
    let a = [d32::ONE, d32::ZERO];
    let constant = [d32::ONE; 2];
    for f in [spearman::<d32, d32>, kendall_tau_b::<d32, d32>] {
        assert_eq!(f(&[], &[]), Err(ConversionError::Invalid));
        assert_eq!(f(&a, &[]), Err(ConversionError::Invalid));
        assert_eq!(f(&a, &constant), Err(ConversionError::DivisionByZero));
        assert_eq!(f(&constant, &a), Err(ConversionError::DivisionByZero));
        for v in [d32::INFINITY, -d32::INFINITY, d32::NAN, d32::SNAN] {
            let invalid = [d32::ONE, v];
            assert_eq!(f(&a, &invalid), Err(ConversionError::NonFinite));
            assert_eq!(f(&invalid, &a), Err(ConversionError::NonFinite));
        }
    }
}

#[test]
fn more_than_u32_max_pairs() -> Test {
    let x: Vec<_> = (0..100_000).map(Fixed32::<0>::from_raw).collect();
    let y: Vec<_> = x.iter().copied().rev().collect();
    let expected = QuadraticSurd::from(-Rational::ONE);
    assert_eq!(spearman(&x, &y)?, expected);
    assert_eq!(kendall_tau_b(&x, &y)?, expected);
    Ok(())
}
