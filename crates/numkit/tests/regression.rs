//! Exact least-squares coefficients from finite pairs.
use numkit::{
    Bid32, Bid64, Bid256, ConversionError, Dpd128, ExactRegression, Fixed32, Fixed64, Fixed256,
    Rounding, Scaled128, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type F = Fixed64<2>;

#[test]
fn centered_fractions_across_splits() -> Test {
    for line in include_str!("regression.txt").lines() {
        let row = line
            .split_whitespace()
            .map(str::parse::<i64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [s, sf, sc, b, bf, bc, inputs @ ..] = row.as_slice() else {
            return Err("incomplete regression vector".into());
        };
        let mut pairs = Vec::new();
        let (rows, rest) = inputs.as_chunks::<2>();
        assert!(rows.len() >= 2 && rest.is_empty());
        for [x, y] in rows {
            pairs.push((F::from_raw(100 * x), F::from_raw(100 * y)));
        }
        for _ in 0..pairs.len() {
            for i in 0..=pairs.len() {
                let (mut first, mut second) =
                    (ExactRegression::<F>::new(), ExactRegression::<F, 4>::new());
                let (left, right) = pairs.split_at(i);
                for &(x, y) in left {
                    first.push(x, y)?;
                }
                for &(x, y) in right.iter().rev() {
                    second.push(x, y)?;
                }
                first.merge(&second)?;
                assert_eq!(first.len(), pairs.len() as u64);
                assert_eq!(first.slope()?.raw(), *s, "{line}");
                assert_eq!(first.intercept()?.raw(), *b, "{line}");
                for (mode, slope, intercept) in
                    [(Rounding::Floor, sf, bf), (Rounding::Ceiling, sc, bc)]
                {
                    let (a, sa) = first.slope_round(mode)?;
                    let (b, sb) = first.intercept_round(mode)?;
                    assert_eq!(a.raw(), *slope);
                    assert_eq!(b.raw(), *intercept);
                    assert_eq!(sa.contains(Status::INEXACT), sf != sc);
                    assert_eq!(sb.contains(Status::INEXACT), bf != bc);
                }
                let exact = |n: i64, ok: bool| {
                    if ok {
                        Ok(F::from_raw(n))
                    } else {
                        Err(ConversionError::Inexact)
                    }
                };
                assert_eq!(first.slope_exact(), exact(*s, sf == sc));
                assert_eq!(first.intercept_exact(), exact(*b, bf == bc));
            }
            pairs.rotate_left(1);
        }
    }
    Ok(())
}

#[test]
fn zero_variance_and_failed_updates() -> Test {
    let mut fit = ExactRegression::<Bid64, 1>::new();
    assert!(fit.is_empty());
    assert_eq!(fit.slope(), Err(ConversionError::Invalid));
    assert_eq!(fit.intercept(), Err(ConversionError::Invalid));
    fit.push(Bid64::ONE, Bid64::ONE)?;
    fit.push(Bid64::ONE, Bid64::ZERO)?;
    assert_eq!(fit.slope(), Err(ConversionError::DivisionByZero));
    assert_eq!(fit.intercept(), Err(ConversionError::DivisionByZero));
    fit.push(Bid64::ZERO, Bid64::ONE)?;
    let mut other = ExactRegression::<Bid64>::new();
    // Only the last column, y², needs an additional position.
    let y = "1e9".parse()?;
    other.push(Bid64::ONE, y)?;
    assert_eq!(fit.push(Bid64::ONE, y), Err(ConversionError::Range));
    assert_eq!(fit.merge(&other), Err(ConversionError::Range));
    assert_eq!(
        fit.push(Bid64::ONE, Bid64::NAN),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        fit.push(Bid64::INFINITY, y),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(fit.len(), 3);
    assert_eq!(fit.slope_exact()?, "-0.5".parse()?);
    assert_eq!(fit.intercept_exact()?, Bid64::ONE);
    other.merge(&fit)?;
    assert_eq!(other.len(), 4);
    assert_eq!(other.intercept_exact()?, Bid64::ONE);
    Ok(())
}

#[test]
fn wide_products_count_overflow_and_translation() -> Test {
    type Z = Fixed256<0>;
    let mut fit = ExactRegression::<Z>::new();
    fit.push(Z::MIN, Z::MIN)?;
    fit.push(Z::MAX, Z::MAX)?;
    for _ in 0..62 {
        fit.merge(&fit.clone())?;
    }
    assert_eq!(fit.merge(&fit.clone()), Err(ConversionError::Range));
    assert_eq!(fit.len(), 1 << 63);
    assert_eq!(fit.slope_exact()?, Z::from_i128(1));
    assert_eq!(fit.intercept_exact()?, Z::ZERO);
    let mut fit = ExactRegression::<Z>::new();
    for offset in [0, -1, -4] {
        let x = Z::MAX.checked_add(Z::from_i128(offset))?;
        fit.push(x, x.checked_add(Z::from_i128(-3))?)?;
    }
    assert_eq!(fit.slope_exact()?, Z::from_i128(1));
    assert_eq!(fit.intercept_exact()?, Z::from_i128(-3));
    Ok(())
}

#[test]
fn exact_sparse_ratios_and_distant_sticky_bits() -> Test {
    let mut fit = ExactRegression::<Scaled128>::new();
    for scale in [i32::MIN, 0, i32::MAX] {
        fit.push(Scaled128::new(3, scale), Scaled128::new(-6, scale))?;
    }
    assert_eq!(fit.slope_exact()?, Scaled128::new(-2, 0));
    assert_eq!(fit.intercept_exact()?, Scaled128::new(0, 0));

    let mut fit = ExactRegression::<Bid256>::new();
    fit.push("1e-1000000".parse()?, Bid256::ZERO)?;
    fit.push("1e1000000".parse()?, Bid256::ONE)?;
    // 1/(H-t) is strictly above 1/H, even when t/H underflows.
    let lower = "1e-1000000".parse::<Bid256>()?;
    assert_eq!(fit.slope_round(Rounding::Floor)?.0, lower);
    assert_eq!(fit.slope_round(Rounding::Ceiling)?.0, lower.next_up());
    assert_eq!(fit.slope_exact(), Err(ConversionError::Inexact));
    let (b, flags) = fit.intercept_round(Rounding::Floor)?;
    assert_eq!(b, -Bid256::MIN_POSITIVE_SUBNORMAL);
    assert!(flags.contains(Status::INEXACT | Status::UNDERFLOW));
    Ok(())
}

#[test]
fn slope_overflow_does_not_affect_intercept() -> Test {
    let mut fit = ExactRegression::<Bid32>::new();
    fit.push(Bid32::ZERO, -Bid32::MAX)?;
    fit.push(Bid32::MIN_POSITIVE_SUBNORMAL, Bid32::MAX)?;
    let (a, flags) = fit.slope_round(Rounding::HalfEven)?;
    assert_eq!(a, Bid32::INFINITY);
    assert!(flags.contains(Status::OVERFLOW | Status::INEXACT));
    assert_eq!(fit.slope_exact(), Err(ConversionError::Range));
    assert_eq!(fit.intercept_exact()?, -Bid32::MAX);
    type Z = Fixed32<0>;
    let mut fit = ExactRegression::<Z>::new();
    fit.push(Z::ZERO, Z::MIN)?;
    fit.push(Z::from_raw(1), Z::MAX)?;
    assert_eq!(fit.slope(), Err(ConversionError::Range));
    assert_eq!(fit.intercept_exact()?, Z::MIN);
    Ok(())
}

#[test]
fn constant_y_and_mixed_cohorts() -> Test {
    let mut fit = ExactRegression::<Dpd128>::new();
    fit.push("1.0".parse()?, "2.0".parse()?)?;
    fit.push("1.00".parse()?, "2.000".parse()?)?;
    assert_eq!(fit.slope(), Err(ConversionError::DivisionByZero));
    fit.push("-1".parse()?, "2".parse()?)?;
    assert_eq!(fit.slope_exact()?, Dpd128::ZERO);
    assert_eq!(fit.intercept_exact()?, "2".parse()?);
    Ok(())
}
