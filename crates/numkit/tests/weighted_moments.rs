//! Check raw sums against explicit replication and two-pass centering.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    ConversionError::{Invalid, NonFinite, Range},
    Decimal, Population, Rational as R, RationalVariance, RationalWeightedMoments as Weighted,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn expand_frequency_counts() -> Test {
    let r = R::from_integer;
    for a in 0..5 {
        for b in 0..5 {
            for c in 0..5 {
                let mut s = Weighted::new();
                let mut v = RationalVariance::new();
                let mut expanded = Vec::new();
                for (x, w) in [(-7, a), (3, b), (12, c)] {
                    s.push(&r(x), &r(w))?;
                    for _ in 0..w {
                        v.push(&r(x))?;
                        expanded.push(r(x));
                    }
                }
                assert_eq!(s.len(), 3);
                assert_eq!(s.total_weight(), &r(a + b + c));
                assert_eq!(s.mean(), v.mean());
                assert_eq!(s.variance(), v.variance(Population::Entire));
                assert_eq!(s.frequency_variance(), v.variance(Population::Sample));
                if !v.is_empty() {
                    let mut third = R::ZERO;
                    let mut fourth = R::ZERO;
                    for value in expanded {
                        let d = value - v.mean()?;
                        let cube = &d * &d * &d;
                        third += &cube;
                        fourth += cube * d;
                    }
                    assert_eq!(s.third()?, third / r(a + b + c));
                    assert_eq!(s.fourth()?, fourth / r(a + b + c));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn fractional_weights_and_large_common_offset() -> Test {
    let offset: R = "1000000000000000000000000000000000000000000000000".parse()?;
    let mut rows = Vec::new();
    let mut full = Weighted::new();
    let mut scaled = Weighted::new();
    let mut sum = R::ZERO;
    let mut w = R::ZERO;
    let mut q = R::ZERO;
    for i in 1..=9 {
        let value = &offset + R::new(i - 4, 11)?;
        let weight = R::new(i, 15)?;
        sum += &value * &weight;
        w += &weight;
        q += &weight * &weight;
        full.push(&value, &weight)?;
        scaled.push(&value, &R::from_integer(i))?;
        rows.push((value, weight));
    }
    let mean = sum / &w;
    let mut centered = [const { R::ZERO }; 3];
    for (x, weight) in &rows {
        let d = x - &mean;
        let mut term = weight * &d;
        for s in &mut centered {
            term *= &d;
            *s += &term;
        }
    }
    assert_eq!(full.mean()?, mean);
    assert_eq!(full.effective_sample_size()?, &w * &w / &q);
    assert_eq!(full.variance()?, &centered[0] / &w);
    assert_eq!(full.third()?, &centered[1] / &w);
    assert_eq!(full.fourth()?, &centered[2] / &w);
    assert_eq!(full.reliability_variance()?, &centered[0] / (&w - &q / &w));
    assert_eq!(full.reliability_variance()?, scaled.reliability_variance()?);
    assert_eq!(
        full.effective_sample_size()?,
        scaled.effective_sample_size()?
    );
    assert_eq!(full.frequency_variance(), Err(Invalid)); // W = 3 is integral
    for split in 0..=rows.len() {
        let mut left = Weighted::new();
        let mut right = Weighted::new();
        for (x, weight) in &rows[..split] {
            left.push(x, weight)?;
        }
        for (x, weight) in rows[split..].iter().rev() {
            right.push(x, weight)?;
        }
        left.merge(&right)?;
        assert_eq!(left, full);
    }
    Ok(())
}

#[test]
fn zero_and_single_positive_weight() -> Test {
    let mut s = Weighted::default();
    assert!(s.is_empty());
    s.push_decimal(&Decimal::ONE, &"-0E-999999999999999999".parse()?)?;
    assert_eq!(s.len(), 1);
    for answer in [
        s.mean(),
        s.variance(),
        s.reliability_variance(),
        s.frequency_variance(),
        s.third(),
        s.fourth(),
        s.effective_sample_size(),
    ] {
        assert_eq!(answer, Err(Invalid));
    }
    s.push_decimal(&"2.50".parse()?, &"3.0".parse()?)?;
    assert_eq!(s.mean()?, R::new(5, 2)?);
    assert_eq!(s.frequency_variance()?, R::ZERO);
    assert_eq!(s.effective_sample_size()?, R::ONE);
    assert_eq!(s.reliability_variance(), Err(Invalid));
    s.clear();
    assert!(s.is_empty());
    let mut unit = RationalVariance::new();
    for i in -4..7 {
        s.push(&R::from_integer(i), &R::ONE)?;
        unit.push(&R::from_integer(i))?;
    }
    assert_eq!(
        s.reliability_variance()?,
        unit.variance(Population::Sample)?
    );
    assert_eq!(s.effective_sample_size()?, R::from_integer(11));
    Ok(())
}

#[test]
fn transactional_rejections() -> Test {
    assert_eq!(Weighted::with_max_bits(0), Err(Invalid));
    let mut s = Weighted::with_max_bits(4)?;
    s.push(&R::ONE, &R::ONE)?;
    let saved = s.clone();
    let two = R::from_integer(2);
    // Only the fourth power exceeds the cap.
    assert_eq!(s.push(&two, &R::ONE), Err(Range));
    let mut extra = Weighted::new();
    extra.push(&two, &R::ONE)?;
    assert_eq!(s.merge(&extra), Err(Range));
    assert_eq!(s.push(&R::ZERO, &R::from_integer(4)), Err(Range));
    assert_eq!(s.push(&R::from_integer(16), &R::ZERO), Err(Range));
    assert_eq!(s.push(&R::ZERO, &-R::ONE), Err(Invalid));
    assert_eq!(
        s.push_decimal(&Decimal::NAN, &Decimal::ZERO),
        Err(NonFinite)
    );
    assert_eq!(
        s.push_decimal(&Decimal::ONE, &Decimal::INFINITY),
        Err(NonFinite)
    );
    assert_eq!(
        s.push_decimal(&Decimal::ZERO, &"1e9999999".parse()?),
        Err(Range)
    );
    assert_eq!(s, saved);
    s.clear();
    assert_eq!(s.push(&two, &R::ONE), Err(Range));
    s.push(&R::ZERO, &R::ZERO)?;
    for _ in 0..63 {
        s.merge(&s.clone())?;
    }
    let saved = s.clone();
    assert_eq!(s.merge(&saved), Err(Range));
    assert_eq!(s, saved);
    Ok(())
}
