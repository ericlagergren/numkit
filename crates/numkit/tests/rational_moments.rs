//! Exact centered statistics with partitions and transactional failure.
#![cfg(feature = "alloc")]

use numkit::{
    ConversionError::{DivisionByZero, Invalid, NonFinite, Range},
    Decimal, MAX_PRECISION,
    Population::{Entire, Sample},
    QuadraticSurd, Rational as R, RationalRegression as Fit, RationalVariance as Variance,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn python_centered_fractions() -> Test {
    let mut count = 0;
    for line in include_str!("rational_moments.txt").lines() {
        let values = line
            .split_whitespace()
            .map(str::parse::<R>)
            .collect::<Result<Vec<_>, _>>()?;
        let [
            mx,
            my,
            xx,
            yy,
            xy,
            sx,
            sy,
            sxy,
            slope,
            intercept,
            signed_square,
            data @ ..,
        ] = values.as_slice()
        else {
            return Err("incomplete moment reference".into());
        };
        let (pairs, tail) = data.as_chunks::<2>();
        assert!(tail.is_empty() && pairs.len() >= 2);
        let mut full = Fit::new();
        for [x, y] in pairs {
            full.push(x, y)?;
        }
        assert_eq!(full.len(), pairs.len() as u64);
        assert_eq!(&full.x().mean()?, mx);
        assert_eq!(&full.y().mean()?, my);
        for (p, vx, vy, c) in [(Entire, xx, yy, xy), (Sample, sx, sy, sxy)] {
            assert_eq!(&full.x().variance(p)?, vx);
            assert_eq!(&full.y().variance(p)?, vy);
            assert_eq!(&full.covariance(p)?, c);
            assert_eq!(full.x().std_dev(p)?, QuadraticSurd::sqrt(vx.clone())?);
        }
        assert_eq!(&full.slope()?, slope);
        assert_eq!(&full.intercept()?, intercept);
        let r = if signed_square.is_sign_negative() {
            -QuadraticSurd::sqrt(-signed_square)?
        } else {
            QuadraticSurd::sqrt(signed_square.clone())?
        };
        assert_eq!(full.correlation()?, r);

        // Split at every pair of boundaries, reverse within each partition,
        // and combine them in both a left fold and a differently ordered tree.
        for i in 0..=pairs.len() {
            let (a, rest) = pairs.split_at(i);
            for j in 0..=rest.len() {
                let (b, c) = rest.split_at(j);
                let mut states = [Fit::new(), Fit::new(), Fit::new()];
                for (partial, rows) in states.iter_mut().zip([a, b, c]) {
                    for [x, y] in rows.iter().rev() {
                        partial.push(x, y)?;
                    }
                }
                let [a, mut b, c] = states;
                let mut left = a.clone();
                left.merge(&b)?;
                left.merge(&c)?;
                assert_eq!(left, full);
                let mut column = Variance::new();
                column.merge(c.x())?;
                column.merge(a.x())?;
                column.merge(b.x())?;
                assert_eq!(&column, full.x());
                b.merge(&a)?;
                let mut tree = c;
                tree.merge(&b)?;
                assert_eq!(tree, full);
            }
        }
        count += 1;
    }
    assert_eq!(count, 6);
    Ok(())
}

#[test]
fn mixed_streams_and_large_translation() -> Test {
    // Cancellation in the determinants removes more than 6,000 leading digits.
    let shift = format!("1{}", "0".repeat(2999));
    let mut fit = Fit::new();
    let mut variance = Variance::new();
    for (suffix, y) in [("0", "2.000"), ("1", "-0.00"), ("2", "-2")] {
        let x = format!("{shift}{suffix}").parse::<Decimal>()?;
        fit.push_decimal(&x, &y.parse()?)?;
        variance.push_decimal(&x)?;
    }
    let center = format!("{shift}1").parse::<R>()?;
    assert_eq!(fit.x(), &variance);
    assert_eq!(variance.mean()?, center);
    assert_eq!(variance.variance(Sample)?, R::ONE);
    assert_eq!(variance.variance(Entire)?, R::new(2, 3)?);
    assert_eq!(fit.covariance(Sample)?, R::from_integer(-2));
    assert_eq!(fit.slope()?, R::from_integer(-2));
    assert_eq!(fit.intercept()?, &center + &center);
    assert_eq!(fit.correlation()?.as_rational(), Some(&-R::ONE));
    fit.push(&center, &R::ZERO)?;
    assert_eq!(fit.x().variance(Sample)?, R::new(2, 3)?);
    assert_eq!(fit.intercept()?, &center + &center);
    Ok(())
}

#[test]
fn insufficient_rows_and_constant_columns() -> Test {
    let mut fit = Fit::default();
    assert!(fit.is_empty());
    for p in [Entire, Sample] {
        assert_eq!(fit.x().variance(p), Err(Invalid));
        assert_eq!(fit.covariance(p), Err(Invalid));
        assert_eq!(fit.x().std_dev(p), Err(Invalid));
    }
    assert_eq!(fit.x().mean(), Err(Invalid));
    assert_eq!(fit.slope(), Err(Invalid));
    assert_eq!(fit.intercept(), Err(Invalid));
    assert_eq!(fit.correlation(), Err(Invalid));
    fit.push(&R::ONE, &R::ONE)?;
    assert_eq!(fit.x().variance(Entire)?, R::ZERO);
    assert_eq!(fit.covariance(Entire)?, R::ZERO);
    assert_eq!(fit.x().variance(Sample), Err(Invalid));
    assert_eq!(fit.covariance(Sample), Err(Invalid));
    fit.push(&R::ONE, &R::ZERO)?;
    assert_eq!(fit.covariance(Sample)?, R::ZERO);
    assert_eq!(fit.correlation(), Err(DivisionByZero));
    assert_eq!(fit.slope(), Err(DivisionByZero));
    assert_eq!(fit.intercept(), Err(DivisionByZero));
    fit.clear();
    fit.push(&R::ONE, &R::ONE)?;
    fit.push(&R::ZERO, &R::ONE)?;
    assert_eq!(fit.slope()?, R::ZERO);
    assert_eq!(fit.intercept()?, R::ONE);
    assert_eq!(fit.correlation(), Err(DivisionByZero));
    Ok(())
}

#[test]
fn decimal_limits_and_specials() -> Test {
    let mut fit = Fit::new();
    let zero: Decimal = "-0E-999999999999999999".parse()?;
    fit.push_decimal(&zero, &Decimal::ONE)?;
    let before = fit.clone();
    for special in [
        Decimal::NAN,
        Decimal::SNAN,
        Decimal::INFINITY,
        -Decimal::INFINITY,
    ] {
        assert_eq!(fit.push_decimal(&Decimal::ONE, &special), Err(NonFinite));
        assert_eq!(fit.push_decimal(&special, &Decimal::ZERO), Err(NonFinite));
    }
    for exponent in [
        MAX_PRECISION as i64,
        -(MAX_PRECISION as i64) - 1,
        999_999_999_999_999_999,
        -999_999_999_999_999_999,
    ] {
        let x = format!("1e{exponent}").parse::<Decimal>()?;
        assert_eq!(fit.push_decimal(&x, &zero), Err(Range));
        assert_eq!(fit.push_decimal(&Decimal::ONE, &x), Err(Range));
    }
    assert_eq!(fit, before);
    let mut v = Variance::with_max_bits(3)?;
    v.push_decimal(&format!("1.{}", "0".repeat(100)).parse()?)?;
    for text in ["1e9999999", "1e-9999999", "0.1"] {
        assert_eq!(v.push_decimal(&text.parse()?), Err(Range));
    }
    assert_eq!(v.len(), 1);
    assert_eq!(v.mean()?, R::ONE);
    Ok(())
}

#[test]
fn cap_rejects_only_cross_sum_atomically() -> Test {
    assert_eq!(Variance::with_max_bits(0), Err(Invalid));
    assert_eq!(Fit::with_max_bits(0), Err(Invalid));
    let mut fit = Fit::with_max_bits(6)?;
    fit.push(&R::ONE, &R::new(3, 2)?)?;
    let saved = fit.clone();
    let x = R::new(5, 6)?;
    // The resulting marginal sums of squares are 61/36 and 53/18.
    // Only the cross sum 79/36 needs a seven-bit numerator.
    assert_eq!(fit.push(&x, &x), Err(Range));
    assert_eq!(fit, saved);
    let mut extra = Fit::new();
    extra.push(&x, &x)?;
    assert_eq!(fit.merge(&extra), Err(Range));
    assert_eq!(fit, saved);
    extra.merge(&fit)?;
    assert_eq!(extra.len(), 2);
    fit.clear();
    assert_eq!(fit.push(&R::ONE, &R::from_integer(8)), Err(Range));
    assert!(fit.is_empty());
    let mut v = Variance::with_max_bits(6)?;
    v.merge(extra.x())?;
    // Doubling 61/36 reduces to 61/18 and still fits. Adding one does not.
    v.merge(extra.x())?;
    let mut unit = Variance::new();
    unit.push(&R::ONE)?;
    let old = v.clone();
    assert_eq!(v.merge(&unit), Err(Range));
    assert_eq!(v, old);
    v.clear();
    assert_eq!(v.push(&R::from_integer(8)), Err(Range));
    assert!(v.is_empty());
    Ok(())
}

#[test]
fn full_count_and_overflow() -> Test {
    let mut power = Fit::new();
    power.push(&R::ZERO, &R::ZERO)?;
    let mut full = Fit::new();
    full.push(&R::ONE, &-R::ONE)?;
    // One exceptional pair and 2 + 4 + ... + 2^63 zero pairs.
    for _ in 1..64 {
        power.merge(&power.clone())?;
        full.merge(&power)?;
    }
    assert_eq!(full.len(), u64::MAX);
    let n = u128::from(u64::MAX);
    let population = R::new(i128::from(u64::MAX - 1), n * n)?;
    assert_eq!(full.x().variance(Entire)?, population);
    assert_eq!(full.covariance(Entire)?, -population);
    assert_eq!(full.x().variance(Sample)?, R::new(1, n)?);
    let saved = full.clone();
    assert_eq!(full.push(&R::ZERO, &R::ZERO), Err(Range));
    assert_eq!(full.merge(&power), Err(Range));
    assert_eq!(full, saved);
    Ok(())
}
